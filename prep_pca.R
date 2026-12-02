# =====================================================================
# prep_pca.R  —  앱 배포 전에 "내 컴퓨터에서 한 번만" 실행하는 파일
#
#   준비물: 이 파일과 같은 폴더에 shoes/ (0001.png ~ 2000.png), shoes_meta.csv
#
#   만드는 파일 (이 3개 + shoes_meta.csv만 있으면 앱이 돌아감)
#     1) shoe_pca_model.rds : PCA 결과 (앞 300개 PC만 남겨서 용량 축소)
#     2) shoe_images.rds    : 사진 2000장을 파일 하나로 묶은 것
#     3) pca_results.rds    : 2000장 전체로 미리 계산한 결과 (섹션 5, 6, 8에서 사용)
#
#   왜 따로 하나?  2000장 전체에 대한 계산은 몇십 초 걸림
#   → 앱이 켜질 때마다 하면 느려지므로 미리 한 번 계산해서 저장 (효율)
# =====================================================================
library(png)


# ---- 1. 사진 불러오기 (P2 코드 그대로) ----
shoe_files <- list.files('shoes', pattern = '\\.png$', full.names = TRUE)

img_list <- lapply(shoe_files, function(file) {
  as.vector(readPNG(file))})
shoe_matrix <- do.call(rbind, img_list)   # 2000 x 4096

shoes_meta <- read.csv('shoes_meta.csv')   # 행 순서 = 0001.png, 0002.png, ... 순서
stopifnot(length(shoe_files) > 0, nrow(shoes_meta) == nrow(shoe_matrix))
labels <- shoes_meta$category

# 사진 2000장을 파일 하나로 저장 (0~1 값을 0~255 정수로 → 원본과 같은 값, 용량은 작게)
shoe_images <- matrix(as.raw(round(shoe_matrix * 255)), nrow = nrow(shoe_matrix))
saveRDS(shoe_images, 'shoe_images.rds')


# ---- 2. PCA (P2 코드 그대로) ----
# scale. = FALSE : 모든 픽셀이 같은 단위(0~1 밝기)라서 표준화할 필요가 없음
shoe_pca <- prcomp(shoe_matrix, center = TRUE, scale. = FALSE)

K_max <- 300
x_all <- shoe_pca$x[, 1:K_max]                       # 2000 x 300 점수
centered <- sweep(shoe_matrix, 2, shoe_pca$center)  # 사진 - 평균 신발


# ---- 3. best match 카테고리 일치율 (P2 7-4 closest match를 2000장 전체에 적용) ----
# 각 신발마다 "자기 자신을 뺀 나머지 중 가장 가까운 신발"을 찾고
# 그 신발의 카테고리가 같은지 확인 → 같은 비율
best_match_rate <- function(Q, S) {
  # Q: 찾을 신발들의 점수, S: 카탈로그 점수 (행 순서가 같음)
  D <- outer(rowSums(Q^2), rowSums(S^2), '+') - 2 * tcrossprod(Q, S)  # 거리^2
  diag(D) <- Inf                                    # 자기 자신은 제외
  best <- max.col(-D, ties.method = 'first')        # 각 행에서 가장 가까운 신발
  mean(labels[best] == labels)
}

K_grid <- c(1, 2, 3, 5, 10, 15, 20, 30, 40, 50, 75, 100, 150, 200, 300)

match_rate <- sapply(K_grid, function(K) {
  S <- x_all[, 1:K, drop = FALSE]
  best_match_rate(S, S)
})

# 비교 기준: PCA 없이 4096개 픽셀 그대로 비교
pixel_rate <- best_match_rate(shoe_matrix, shoe_matrix)

# 추천 K: 일치율이 최고값에서 1%p 이내인 K 중 가장 작은 값
rec_K <- min(K_grid[match_rate >= max(match_rate) - 0.01])


# ---- 4. 재구성 오차 (P2 Step 6를 2000장 전체에 적용) ----
# 실제로 K개 PC로 재구성한 사진과 원본의 차이 (전체 대비 %)
# → 앱에서 "100% - 누적 분산"과 같다는 걸 보여줌
total_error <- mean(centered^2)
rebuild_err <- sapply(K_grid, function(K) {
  rebuilt <- x_all[, 1:K, drop = FALSE] %*% t(shoe_pca$rotation[, 1:K, drop = FALSE])
  mean((centered - rebuilt)^2) / total_error
})


# ---- 5. 왜 PC1인가: 임의의 방향 100개로 투영했을 때의 분산 ----
set.seed(123)
directions <- matrix(rnorm(ncol(shoe_matrix) * 100), ncol = 100)
directions <- sweep(directions, 2, sqrt(colSums(directions^2)), '/')  # 길이 1로
random_var <- apply(centered %*% directions, 2, var)
pc_var     <- shoe_pca$sdev[1:5]^2


# ---- 6. PCA가 약한 경우: 사진을 바꾸면 best match가 유지되나? ----
pixel_index <- matrix(1:ncol(shoe_matrix), 64, 64)   # [행 = 세로, 열 = 가로]

flip_index  <- as.vector(pixel_index[, 64:1])                           # 좌우 반전
shift_index <- as.vector(cbind(matrix(NA, 64, 5), pixel_index[, 1:59])) # 오른쪽으로 5픽셀

transformed <- list(
  flip  = shoe_matrix[, flip_index],
  shift = shoe_matrix[, shift_index],
  dark  = shoe_matrix * 0.8
)
transformed$shift[is.na(transformed$shift)] <- 1    # 밀려서 빈 곳은 흰색

S_rec <- x_all[, 1:rec_K]
robust <- c(original = best_match_rate(S_rec, S_rec))
for (type in names(transformed)) {
  Q <- sweep(transformed[[type]], 2, shoe_pca$center) %*% shoe_pca$rotation[, 1:rec_K]
  robust[type] <- best_match_rate(Q, S_rec)
}


# ---- 7. 용량 줄여서 저장 ----
shoe_pca$total_sq <- rowSums(shoe_pca$x^2)   # 각 신발이 평균에서 떨어진 정도 (모든 PC 사용)
shoe_pca$rotation <- shoe_pca$rotation[, 1:K_max]
shoe_pca$x        <- x_all
saveRDS(shoe_pca, 'shoe_pca_model.rds')

saveRDS(
  list(K_grid = K_grid, match_rate = match_rate, pixel_rate = pixel_rate,
       rec_K = rec_K, rebuild_err = rebuild_err,
       random_var = random_var, pc_var = pc_var, robust = robust),
  'pca_results.rds'
)


# ---- 결과 확인 ----
print(data.frame(K = K_grid,
                 best_match_same_category = round(match_rate, 3),
                 rebuild_error = round(rebuild_err, 3)))
cat('All pixels:', round(pixel_rate, 3), '\n')
cat('Recommended K:', rec_K, '\n')
cat('PC1 variance / largest random direction:', round(pc_var[1] / max(random_var), 1), '\n')
print(round(robust, 3))
