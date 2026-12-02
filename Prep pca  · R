# =====================================================================
# prep_pca.R  —  앱 배포 전에 "내 컴퓨터에서 한 번만" 실행하는 파일
#
#   만드는 파일
#     1) shoe_pca_model.rds : PCA 결과 (앞 300개 PC만 남겨서 용량 축소)
#     2) pca_accuracy.rds   : K별 "카테고리 맞히기" 정확도 (탭 3에서 사용)
#
#   왜 따로 하나?  PCA와 정확도 계산은 몇십 초 걸리기 때문에
#   앱이 켜질 때마다 하면 느려짐 → 미리 계산해서 저장해두고 앱은 읽기만 함
# =====================================================================
library(png)

# ---- 1. 사진 불러오기 (P2 코드 그대로) ----
shoe_files <- list.files('shoes', pattern = '\\.png$', full.names = TRUE)

img_list <- lapply(shoe_files, function(file) {
  as.vector(readPNG(file))})
shoe_matrix <- do.call(rbind, img_list)   # 2000 x 4096

shoes_meta <- read.csv('shoes_meta.csv')   # 행 순서 = 0001.png, 0002.png, ... 순서여야 함
stopifnot(nrow(shoes_meta) == nrow(shoe_matrix))


# ---- 2. PCA (P2 코드 그대로) ----
shoe_pca <- prcomp(shoe_matrix, center = TRUE, scale. = FALSE)


# ---- 3. 용량 줄이기 ----
# 전체를 저장하면 rotation(4096 x 2000) + x(2000 x 2000) 때문에 100MB 가까이 됨
# 앱에서는 K를 최대 300까지만 쓰므로 앞 300개만 남김
K_max <- 300

# 각 신발이 평균에서 얼마나 떨어져 있는지 (= 모든 PC 점수의 제곱합)
# → 앱에서 "이 사진이 카탈로그 신발들과 비교해 얼마나 특이한가" 계산에 사용
shoe_pca$total_sq <- rowSums(shoe_pca$x^2)

shoe_pca$rotation <- shoe_pca$rotation[, 1:K_max]
shoe_pca$x        <- shoe_pca$x[, 1:K_max]
# sdev(분산 설명력)는 전체를 그대로 둠

saveRDS(shoe_pca, 'shoe_pca_model.rds')


# ---- 4. K별 정확도 (leave-one-out) ----
# 각 신발을 하나씩 빼고 → 나머지 1999개 중 가장 가까운 5개를 찾고
# → 그 5개의 다수결 카테고리가 실제 카테고리와 같은지 확인
# 앱의 "Looks like Boots" 예측과 똑같은 방법이라, 이 정확도 = 앱 예측의 정확도
knn_accuracy <- function(S, labels, k_nn = 5) {
  sq <- rowSums(S^2)
  D  <- outer(sq, sq, '+') - 2 * tcrossprod(S)   # 모든 신발 쌍의 거리^2
  diag(D) <- Inf                                 # 자기 자신은 제외

  predicted <- apply(D, 1, function(d) {
    neighbours <- labels[order(d)[1:k_nn]]
    names(which.max(table(neighbours)))
  })
  mean(predicted == labels)
}

labels <- shoes_meta$category
K_grid <- c(1, 2, 3, 5, 10, 15, 20, 30, 40, 50, 75, 100, 150, 200, 300)

accuracy <- sapply(K_grid, function(K) {
  knn_accuracy(shoe_pca$x[, 1:K, drop = FALSE], labels)
})

# 비교 기준: PCA 없이 4096개 픽셀 그대로 비교했을 때
pixel_accuracy <- knn_accuracy(shoe_matrix, labels)

saveRDS(
  list(K_grid = K_grid, accuracy = accuracy, pixel_accuracy = pixel_accuracy),
  'pca_accuracy.rds'
)

print(data.frame(K = K_grid, accuracy = round(accuracy, 3)))
cat('All pixels:', round(pixel_accuracy, 3), '\n')
