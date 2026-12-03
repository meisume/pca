# =====================================================================
# pca_tab.R  —  Project 3 PCA 탭 (한 페이지, 위에서 아래로 읽는 구조)
#
#   1 Choose a shoe                : 신발 고르기 + K (페이지 전체에서 하나)
#   2 Your most similar shoes      : 결과 + 예측 (P2 Shoe Search)
#   3 From photo to scores         : 점수 = 내적 (P2 Step 1, 2, 5 보완)
#   4 How the best match is found  : 거리 (P2 7-4 보완)
#   5 What does each PC mean?      : PC 해석 (P2 Step 3, 4 보완)
#   6 Why does PCA start with PC1? : 최대 분산 방향 (P2 7-3 보완)
#   7 How many PCs do we need?     : K 선택 근거 (P2 분산 막대 + Step 6 보완)
#   8 Why K changes the best match (P2 7-4 보완)
#   9 Where PCA struggles          : 한계 (P2에 없던 내용)
#   Takeaways
#
#   필요한 파일: shoes_meta.csv, shoe_pca_model.rds, shoe_images.rds,
#                pca_results.rds (rds 3개는 prep_pca.R로 생성)
#                selfcheck/ (교수님 테스트 사진 + labels.csv, 없으면 자동으로 빠짐)
# =====================================================================
library(shiny)
library(bslib)
library(ggplot2)
library(png)
library(jpeg)


# ---------------------------------------------------------------------
# 0. 앱이 켜질 때 한 번만 읽기 (PCA를 다시 계산하지 않아서 빠름)
# ---------------------------------------------------------------------
shoe_pca    <- readRDS('shoe_pca_model.rds')
results     <- readRDS('pca_results.rds')
shoe_images <- readRDS('shoe_images.rds')    # 행 하나 = 신발 하나 (0~255)
shoes_meta  <- read.csv('shoes_meta.csv')

n_shoes  <- nrow(shoe_pca$x)          # 2000
K_max    <- ncol(shoe_pca$x)          # 300
n_pixels <- length(shoe_pca$center)   # 4096
rec_K    <- results$rec_K             # 추천 K (prep_pca.R에서 계산)

# P2에서는 summary(shoe_pca)를 두 번 호출 → sdev로 한 번만 계산
explained_var  <- shoe_pca$sdev^2 / sum(shoe_pca$sdev^2)
cumulative_var <- cumsum(explained_var)

# cum_sq[i, K] = 신발 i의 처음 K개 점수의 제곱합 (거리 계산을 빠르게 하려고 미리 계산)
cum_sq <- t(apply(shoe_pca$x^2, 1, cumsum))

cat_colors <- c(
  'Boots'    = '#D55E00',   # 색약인 사람도 구분하기 쉬운 색 (Okabe-Ito)
  'Sandals'  = '#E69F00',
  'Shoes'    = '#0072B2',
  'Slippers' = '#CC79A7'
)
main_color <- '#5B3A9E'

# 모든 ggplot 그래프에 같은 스타일
pca_theme <- theme_minimal(base_size = 15) +
  theme(plot.title    = element_text(face = 'bold', size = 16),
        plot.subtitle = element_text(color = 'grey40', size = 12),
        axis.title    = element_text(color = 'grey30'),
        panel.grid.minor = element_blank(),
        legend.text   = element_text(size = 13))

transform_labels <- c(flip  = 'Flip left-right',
                      shift = 'Shift 5 px right',
                      dark  = 'Make darker')

# PC1~PC3 이름: 앱의 -2SD ~ +2SD 그림을 보고 우리가 붙인 해석 (PCA가 정한 이름이 아님)
pc_names <- c('tall and light  <->  low and dark',
              'low and flat  <->  tall with a dark top',
              'dark ankle shoe  <->  light sneaker')

# 신발 지도용 (고정된 값이라 한 번만 만듦)
map_df <- data.frame(
  id = seq_len(n_shoes),
  PC1 = shoe_pca$x[, 1],
  PC2 = shoe_pca$x[, 2],
  Category = shoes_meta$category
)


# ---------------------------------------------------------------------
# 1. 도우미 함수
# ---------------------------------------------------------------------

# 사진(4096 픽셀) → 처음 K개 PC 점수
# score_j = (사진 - 평균) · 고유신발_j   (내적)
get_score <- function(pixels, K) {
  eigenshoes <- shoe_pca$rotation[, 1:K, drop = FALSE]
  as.vector(crossprod(eigenshoes, pixels - shoe_pca$center))
}

# 점수 K개 → 사진으로 복원: 평균 + 점수1 x 고유신발1 + ... (P2 Step 6)
rebuild_shoe <- function(scores) {
  K <- length(scores)
  shoe_pca$center + as.vector(shoe_pca$rotation[, 1:K, drop = FALSE] %*% scores)
}

# 모든 카탈로그 신발까지의 거리 = sqrt( sum_k (내 점수_k - 신발 점수_k)^2 )
# 효율: (a - b)^2 = a^2 - 2ab + b^2 로 풀고, 카탈로그 쪽 a^2 합은 cum_sq로 미리 계산
all_distances <- function(scores, exclude = NULL) {
  K  <- length(scores)
  d2 <- cum_sq[, K] - 2 * as.vector(shoe_pca$x[, 1:K, drop = FALSE] %*% scores) + sum(scores^2)
  d  <- sqrt(pmax(d2, 0))
  if (!is.null(exclude)) d[exclude] <- Inf   # 자기 자신은 추천하지 않음
  d
}

# 거리가 가장 가까운 신발 n개 (P2 7-4 closest_match 확장)
find_matches <- function(scores, exclude = NULL, n = 5) {
  d <- all_distances(scores, exclude)
  top <- order(d)[1:n]
  data.frame(id = top, category = shoes_meta$category[top], distance = d[top])
}

# K에서의 best match 카테고리 일치율 (prep에서 계산한 값 사이를 이어서 읽기)
match_rate_at <- function(K) {
  approx(results$K_grid, results$match_rate, xout = K, rule = 2)$y
}

# 카탈로그 신발 (PNG 대신 미리 묶어둔 shoe_images에서 꺼냄 → 빠름)
read_catalogue_shoe <- function(id) {
  as.integer(shoe_images[id, ]) / 255
}

# 사진 바꾸기 (섹션 9)
transform_shoe <- function(pixels, type) {
  m <- matrix(pixels, 64, 64)                  # [행 = 세로, 열 = 가로]
  m <- switch(type,
              flip  = m[, 64:1],
              shift = cbind(matrix(1, 64, 5), m[, 1:59]),
              dark  = m * 0.8)
  as.vector(m)
}

# 64x64 사진 그리기 (P2의 plot(as.raster(...)) 방식)
show_shoe <- function(pixels, title = '', highlight = FALSE) {
  plot(as.raster(matrix(pmin(pmax(pixels, 0), 1), 64, 64)))
  if (highlight) rect(0, 0, 64, 64, border = main_color, lwd = 4)
  title(main = title, cex.main = 1.3, font.main = 2, col.main = '#222222')
}

# +, - 가 섞인 값(차이, 고유신발)을 그림으로: 회색 = 0, 흰색 = +, 검은색 = -
show_signed <- function(values, title = '') {
  show_shoe(0.5 + values / (2 * max(abs(values))), title)
}

# 그림 사이의 기호 또는 글자
show_symbol <- function(symbol, cex = 2.2) {
  plot.new()
  text(0.5, 0.5, symbol, cex = cex, col = 'grey30')
}

# 사용자 사진 → 카탈로그와 같은 64x64 흑백
photo_to_pixels <- function(path, name = path) {
  ext <- tolower(tools::file_ext(name))
  img <- if (ext == 'png') readPNG(path) else readJPEG(path)

  # 컬러 → 흑백, 투명한 부분은 흰색
  if (length(dim(img)) == 3) {
    n_ch <- dim(img)[3]
    gray <- if (n_ch >= 3) {
      0.299 * img[, , 1] + 0.587 * img[, , 2] + 0.114 * img[, , 3]
    } else {
      img[, , 1]
    }
    if (n_ch %in% c(2, 4)) {
      alpha <- img[, , n_ch]
      gray  <- gray * alpha + (1 - alpha)
    }
    img <- gray
  }

  # 흰 여백을 더해 정사각형으로 (찌그러지지 않게)
  h <- nrow(img); w <- ncol(img); s <- max(h, w)
  square <- matrix(1, s, s)
  square[(s - h) %/% 2 + 1:h, (s - w) %/% 2 + 1:w] <- img

  # 64 x 64로 줄이기 (같은 칸에 들어가는 픽셀들을 평균)
  if (s < 64) {
    idx <- ceiling(seq_len(64) * s / 64)
    return(as.vector(square[idx, idx]))
  }
  bin <- ceiling(seq_len(s) * 64 / s)
  A <- outer(1:64, bin, '==') * 1
  A <- A / rowSums(A)
  as.vector(A %*% square %*% t(A))
}

# 숫자 카드
metric_card <- function(label, value) {
  div(class = 'pca-metric', div(class = 'pca-metric-label', label), div(class = 'pca-metric-value', value))
}


# ---------------------------------------------------------------------
# 2. 시작할 때 한 번만 계산하는 것들
# ---------------------------------------------------------------------

# 교수님 Self-check 사진 (카탈로그에 없는 사진 + 정답)
selfcheck <- NULL
if (file.exists('selfcheck/labels.csv')) {
  selfcheck <- read.csv('selfcheck/labels.csv')
  selfcheck$pixels <- lapply(file.path('selfcheck', selfcheck$photo), photo_to_pixels)
}

# 섹션 6: 신발 2000장을 "임의의 방향 / PC2 / PC1"에 투영한 값 (P2 7-3 확장)
random_dir <- local({
  set.seed(123)
  v <- rnorm(n_pixels)
  v / sqrt(sum(v^2))                  # 길이 1인 임의의 방향
})
random_proj <- local({
  X <- matrix(as.integer(shoe_images), nrow = n_shoes) / 255
  as.vector(X %*% random_dir) - sum(shoe_pca$center * random_dir)   # (사진 - 평균) · 방향
})

direction_names <- c('A random direction', 'PC2', 'PC1')
strip_df <- data.frame(
  direction = factor(rep(direction_names, each = n_shoes), levels = direction_names),
  value     = c(random_proj, shoe_pca$x[, 2], shoe_pca$x[, 1])
)
strip_var <- tapply(strip_df$value, strip_df$direction, var)


# ---------------------------------------------------------------------
# 3. UI
# ---------------------------------------------------------------------
pca_css <- "
.pca-page { max-width: 1150px; margin: 0 auto; padding: 12px 0 48px; font-size: 16px; line-height: 1.65; color: #222; }
.pca-sec { border: 1px solid #e4e6ea; border-radius: 14px; padding: 24px 28px; margin-bottom: 20px; background: #fff;
           box-shadow: 0 1px 3px rgba(0,0,0,0.04); }
.pca-sec h4 { font-size: 1.4rem; font-weight: 700; margin-bottom: 6px; display: flex; align-items: center; }
.pca-sec h5 { font-size: 1.05rem; font-weight: 700; color: #333; margin-top: 8px; }
.pca-hero { background: #F6F3FC; border-color: #E4DAF4; }
.pca-hero h2 { font-size: 2.1rem; font-weight: 800; margin-bottom: 6px; }
.pca-hero p { font-size: 1.1rem; color: #333; max-width: 850px; }
.pca-num { display: inline-flex; flex: none; width: 30px; height: 30px; border-radius: 50%; background: #5B3A9E; color: #fff;
           font-size: 15px; font-weight: 700; align-items: center; justify-content: center; margin-right: 10px; }
.pca-sub { color: #555; font-size: 15px; margin-bottom: 14px; }
.pca-say { background: #F4F0FB; color: #3A2470; border-left: 4px solid #5B3A9E; border-radius: 0; padding: 12px 16px;
           margin-top: 16px; font-size: 15.5px; }
.pca-formula { background: #FAFAFA; border: 1px solid #eee; border-radius: 10px; padding: 4px 16px; margin: 8px 0 12px; font-size: 17px; }
.pca-steps { display: grid; grid-template-columns: repeat(3, 1fr); gap: 12px; margin-top: 16px; }
.pca-step { background: #fff; border: 1px solid #E4DAF4; border-radius: 10px; padding: 12px 14px; font-weight: 600;
            display: flex; align-items: center; }
.pca-options { display: grid; gap: 10px; align-items: stretch; }
.pca-options-3 { grid-template-columns: 1fr auto 1fr auto 1fr; }
.pca-options-4 { grid-template-columns: 1fr auto 1fr auto 1fr auto 1fr; }
.pca-option { border: 1px solid #E4DAF4; border-radius: 10px; padding: 14px 16px; background: #FBFAFE;
              display: flex; flex-direction: column; justify-content: space-between; }
.pca-option .form-group, .pca-option .shiny-input-container { margin-bottom: 0; }
.pca-option .shiny-file-input-progress { display: none; }
.pca-option-title { font-weight: 700; margin-bottom: 10px; }
.pca-or { align-self: center; color: #888; font-weight: 700; }
.pca-test-btns { display: flex; gap: 6px; }
.pca-test-btns .btn { flex: 1; }
.pca-now { margin-top: 14px; padding: 10px 14px; background: #F5F6F8; border-radius: 8px; font-weight: 600; }
.pca-krow { display: grid; grid-template-columns: 1fr 150px; gap: 24px; align-items: end; margin-top: 18px; }
.pca-badges { display: flex; gap: 10px; flex-wrap: wrap; margin-top: 8px; }
.pca-badge { padding: 6px 14px; border-radius: 999px; font-weight: 700; font-size: 15px; background: #F5F6F8; }
.pca-badge-ok { background: #E3F4E8; color: #1E6B35; }
.pca-badge-no { background: #FBE6E6; color: #9B2C2C; }
.pca-grid2 { display: grid; grid-template-columns: 1fr 1fr; gap: 20px; align-items: start; }
.pca-grid3 { display: grid; grid-template-columns: repeat(3, 1fr); gap: 16px; }
.pca-grid4 { display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px; }
.pca-design { display: grid; grid-template-columns: 1fr 2fr; gap: 24px; align-items: start; }
.pca-design-label { font-weight: 700; font-size: 14px; margin-top: 8px; }
.pca-design-ctrl { display: grid; grid-template-columns: 64px 1fr 64px; gap: 10px; align-items: center; }
.pca-design-ctrl .form-group, .pca-design-ctrl .shiny-input-container { margin-bottom: 0; }
.pca-design-ctrl .irs-min, .pca-design-ctrl .irs-max { display: none; }
.pca-design-btns { display: flex; gap: 8px; margin-top: 8px; }
.pca-design-ends { display: flex; justify-content: space-between; font-size: 12px; color: #777; width: 100%; padding: 0 12px; margin-bottom: 6px; }
.pca-note { margin-top: 16px; padding: 12px 16px; background: #FFF8E6; border: 1px solid #F3E2B3; border-radius: 10px; color: #5C4813; font-size: 15px; }
.pca-map { display: grid; grid-template-columns: 2fr 1fr; gap: 20px; align-items: start; }
.pca-metric { background: #F5F6F8; border-radius: 10px; padding: 12px 16px; }
.pca-metric-label { font-size: 14px; color: #555; }
.pca-metric-value { font-size: 26px; font-weight: 800; color: #5B3A9E; }
.pca-page table { font-size: 15px; }
.pca-page ol li { margin-bottom: 8px; font-size: 16.5px; }
.pca-pills .shiny-options-group { display: flex; gap: 8px; flex-wrap: wrap; }
.pca-pills label.radio-inline { padding: 0; margin: 0; }
.pca-pills input[type=radio] { position: absolute; opacity: 0; }
.pca-pills input[type=radio] + span { display: inline-block; padding: 7px 18px; border: 1px solid #c9cfd8; border-radius: 999px;
                                      cursor: pointer; font-weight: 600; }
.pca-pills input[type=radio]:checked + span { background: #5B3A9E; color: #fff; border-color: #5B3A9E; }
"

# 섹션 틀: 번호 + 제목 + 설명 + 내용
pca_section <- function(num, title, subtitle = NULL, ...) {
  div(class = 'pca-sec',
      h4(if (!is.null(num)) span(class = 'pca-num', num), title),
      if (!is.null(subtitle)) p(class = 'pca-sub', subtitle),
      ...)
}

# 섹션마다 "이 그래프가 말하는 것" 한 줄
pca_say <- function(id) div(class = 'pca-say', textOutput(id, inline = TRUE))

# 신발 고르는 방법 카드
option_card <- function(title, ...) {
  div(class = 'pca-option', div(class = 'pca-option-title', title), ...)
}
or_sep <- function() div(class = 'pca-or', 'or')

choose_cards <- list(
  option_card('Type a catalogue number',
              numericInput('pca_id', NULL, value = 1, min = 1, max = n_shoes, width = '100%')),
  or_sep(),
  option_card('Pick at random',
              actionButton('pca_random', 'Random shoe', icon = icon('shuffle'), class = 'w-100')),
  or_sep(),
  option_card('Upload your own photo',
              fileInput('pca_upload', NULL, buttonLabel = 'Browse', placeholder = 'png or jpg',
                        accept = c('.png', '.jpg', '.jpeg'), width = '100%'))
)
if (!is.null(selfcheck)) {
  choose_cards <- c(choose_cards, list(
    or_sep(),
    option_card('Try a test photo',
                div(class = 'pca-test-btns',
                    lapply(seq_len(nrow(selfcheck)), function(i) {
                      actionButton(paste0('pca_test_', i), as.character(i))
                    })))
  ))
}


pca_ui <- nav_panel(
  'PCA',
  withMathJax(),
  div(
    class = 'pca-page',
    tags$style(HTML(pca_css)),

    # ---- 소개 ----
    div(class = 'pca-sec pca-hero',
        h2('Shoe finder'),
        p(paste0('Pick or upload a shoe and we find the most similar shoes among ',
                 format(n_shoes, big.mark = ','), ' catalogue shoes. PCA turns each photo (',
                 format(n_pixels, big.mark = ','),
                 ' pixels) into a few numbers called scores, and we compare those scores.')),
        div(class = 'pca-steps',
            div(class = 'pca-step', span(class = 'pca-num', '1'), 'Choose a shoe'),
            div(class = 'pca-step', span(class = 'pca-num', '2'), 'See similar shoes'),
            div(class = 'pca-step', span(class = 'pca-num', '3'), 'Scroll down to see how and why'))
    ),

    # ---- 1. 신발 고르기 ----
    pca_section(
      1, 'Choose a shoe', 'Pick one of these options. Everything below updates for that shoe.',
      div(class = paste('pca-options', if (is.null(selfcheck)) 'pca-options-3' else 'pca-options-4'),
          choose_cards),
      uiOutput('pca_now'),
      div(class = 'pca-krow',
          sliderInput('pca_k', 'Number of PCs (K)', min = 1, max = K_max,
                      value = rec_K, step = 1, width = '100%'),
          numericInput('pca_k_num', 'or type K', value = rec_K, min = 1, max = K_max, width = '100%')),
      p(class = 'pca-sub',
        paste0('K = how many scores describe each shoe. More K keeps more detail, but also more noise. ',
               'K = ', rec_K, ' finds matches about as well as any K. Details in section 8.'))
    ),

    # ---- 2. 결과 ----
    pca_section(
      2, 'Your most similar shoes', 'd = distance between scores (smaller = more similar, see section 5).',
      plotOutput('pca_matches_plot', height = '240px'),
      uiOutput('pca_badges'),
      uiOutput('pca_photo_check'),
      pca_say('pca_match_say')
    ),

    # ---- 3. eigenshoe란? (새로 추가) ----
    pca_section(
      3, 'What is an eigenshoe, and how do we get it?',
      paste0('An eigenshoe is a pattern of 4,096 pixel weights: one typical way in which shoes differ from the average shoe. ',
             'White pixels get brighter and black pixels get darker when we move along it; gray means no change.'),
      plotOutput('pca_eigen_plot', height = '210px'),
      h5('How we compute them from the 2,000 catalogue photos'),
      div(class = 'pca-grid3',
          div(class = 'pca-metric',
              div(class = 'pca-metric-label', 'Step 1. Subtract the average shoe'),
              p('$$\\mathbf{x}_i - \\bar{\\mathbf{x}}, \\quad i = 1, \\dots, 2000$$')),
          div(class = 'pca-metric',
              div(class = 'pca-metric-label', 'Step 2. Covariance matrix (4096 x 4096)'),
              p('$$S = \\frac{1}{n-1} \\sum_{i=1}^{n} (\\mathbf{x}_i - \\bar{\\mathbf{x}})(\\mathbf{x}_i - \\bar{\\mathbf{x}})^\\top$$')),
          div(class = 'pca-metric',
              div(class = 'pca-metric-label', 'Step 3. Eigenvectors of S'),
              p('$$S\\,\\mathbf{v}_j = \\lambda_j \\mathbf{v}_j, \\quad \\lambda_1 \\ge \\lambda_2 \\ge \\dots$$'))),
      pca_say('pca_eigen_say')
    ),

    # ---- 4. 사진 → 점수 (내적) ----
    pca_section(
      4, 'From photo to scores',
      'Each score is an inner product: subtract the average shoe, multiply pixel by pixel with an eigenshoe, and add everything up.',
      div(class = 'pca-formula',
          p('$$\\text{score}_j \\;=\\; (\\mathbf{x} - \\bar{\\mathbf{x}}) \\cdot \\mathbf{v}_j
              \\;=\\; \\sum_{p=1}^{4096} (x_p - \\bar{x}_p)\\, v_{jp}$$'),
          p(class = 'pca-sub', style = 'text-align:center; margin-top:-8px;',
            'x = your shoe,  x-bar = average shoe,  v_j = eigenshoe j (gray = 0, white = +, black = -). What eigenshoes are: section 3.')),
      plotOutput('pca_inner_plot', height = '220px'),
      div(class = 'pca-grid2',
          div(h5('Your first scores'), tableOutput('pca_scores_table')),
          div(h5('Check: put the scores back together'),
              div(class = 'pca-formula',
                  p('$$\\hat{\\mathbf{x}} \\;=\\; \\bar{\\mathbf{x}} + \\sum_{j=1}^{K} \\text{score}_j \\, \\mathbf{v}_j$$')))),
      plotOutput('pca_decomp_plot', height = '210px'),
      pca_say('pca_decomp_say')
    ),

    # ---- 5. 거리 ----
    pca_section(
      5, 'How the best match is found',
      'We compare your K scores with the K scores of every catalogue shoe. The shoe with the smallest distance is the best match.',
      div(class = 'pca-formula',
          p('$$d(\\text{you}, \\text{shoe}) \\;=\\; \\sqrt{\\sum_{j=1}^{K} \\left(\\text{score}_j^{\\,\\text{you}} - \\text{score}_j^{\\,\\text{shoe}}\\right)^2}$$')),
      div(class = 'pca-grid2',
          div(h5('Scores side by side (first 10 PCs)'),
              plotOutput('pca_dist_bars', height = '320px')),
          div(h5('The same idea on a map (PC1 and PC2 only)'),
              plotOutput('pca_map', height = '320px', click = 'pca_map_click'),
              uiOutput('pca_clicked_ui'))),
      pca_say('pca_dist_say')
    ),

    # ---- 6. PC의 의미 ----
    pca_section(
      6, 'What does each PC mean?',
      'Start from the average shoe and move along one PC, from -2 to +2 standard deviations.',
      div(class = 'pca-pills',
          radioButtons('pca_pc', NULL, inline = TRUE,
                       choiceNames = paste0('PC', 1:5, ' (', round(explained_var[1:5] * 100, 1), '%)'),
                       choiceValues = 1:5)),
      plotOutput('pca_morph_plot', height = '200px'),
      div(class = 'pca-grid2',
          plotOutput('pca_pc_box', height = '240px'),
          pca_say('pca_pc_say')),
      div(class = 'pca-note',
          strong('A PC is not one clean feature. '),
          'PCA finds directions where pixel values vary the most; it does not look for features like height or width. ',
          'Features that change together end up in the same PC: PC1 makes the shoe taller and lighter at the same time, ',
          'not just taller. Later PCs must be at right angles to earlier ones, so they mix even more features. ',
          'The names we give PCs are our interpretation of the pictures, not something PCA decides.')
    ),

    # ---- 7. 왜 PC1부터 ----
    pca_section(
      7, 'Why does PCA start with PC1?',
      paste0('Each dot is one of the ', format(n_shoes, big.mark = ','),
             ' shoes. We look at all shoes from one direction and see how spread out they are.'),
      plotOutput('pca_strip_plot', height = '300px'),
      div(class = 'pca-grid2',
          div(h5('The two ends of PC1'), plotOutput('pca_ends_plot', height = '200px')),
          pca_say('pca_strip_say'))
    ),

    # ---- 8. K 선택 ----
    pca_section(
      8, 'How many PCs do we need?', NULL,
      uiOutput('pca_k_cards'),
      br(),
      div(class = 'pca-grid3',
          plotOutput('pca_cumvar_plot', height = '280px'),
          plotOutput('pca_error_plot',  height = '280px'),
          plotOutput('pca_rate_plot',   height = '280px')),
      pca_say('pca_k_say')
    ),

    # ---- 9. K에 따라 바뀌는 best match ----
    pca_section(
      9, 'Why K changes the best match',
      'Top row: your shoe as PCA sees it with K PCs. Bottom row: the best match for that K, seen the same way.',
      plotOutput('pca_kmatch_plot', height = '430px'),
      pca_say('pca_kmatch_say')
    ),

    # ---- 10. 한계 ----
    pca_section(
      10, 'Where PCA struggles',
      'Change your shoe photo slightly and search again.',
      div(class = 'pca-pills',
          radioButtons('pca_transform', NULL, inline = TRUE,
                       choiceNames = unname(transform_labels),
                       choiceValues = names(transform_labels))),
      plotOutput('pca_robust_plot', height = '240px'),
      uiOutput('pca_robust_cards'),
      pca_say('pca_robust_say')
    ),

    # ---- 11. 신발 디자인하기 ----
    pca_section(
      11, 'Design your own shoe',
      'Start from the average shoe (all sliders at 0) and move one PC at a time, in standard deviations. PCA draws the shoe (average + score x eigenshoe) and finds the closest real shoes.',
      div(class = 'pca-design',
          div(lapply(1:3, function(j) {
                div(div(class = 'pca-design-label',
                        paste0('PC', j, ': ', pc_names[j], ' (', round(explained_var[j] * 100, 1), '%)')),
                    # 슬라이더 양 끝에 "끝까지 밀면 이렇게 된다" 그림 (-2 SD, +2 SD)
                    div(class = 'pca-design-ctrl',
                        plotOutput(paste0('pca_design_lo_', j), height = '64px', width = '64px'),
                        sliderInput(paste0('pca_design_', j), NULL,
                                    min = -3, max = 3, value = 0, step = 0.1, ticks = FALSE, width = '100%'),
                        plotOutput(paste0('pca_design_hi_', j), height = '64px', width = '64px')),
                    div(class = 'pca-design-ends', span('-2 SD'), span('+2 SD')))
              }),
              div(class = 'pca-design-btns',
                  actionButton('pca_design_reset', 'Reset to average', class = 'btn-sm'),
                  actionButton('pca_design_mine', 'Start from my shoe', class = 'btn-sm'))),
          plotOutput('pca_design_plot', height = '200px')),
      pca_say('pca_design_say')
    ),

    # ---- 결론 ----
    pca_section(NULL, 'Takeaways', NULL, uiOutput('pca_takeaways'))
  )
)


# ---------------------------------------------------------------------
# 4. Server
# ---------------------------------------------------------------------
pca_server <- function(input, output, session) {

  # ================= 고른 신발 (페이지 전체가 공유) =================

  source_type <- reactiveVal('catalogue')   # 'catalogue', 'upload', 'test'
  test_id     <- reactiveVal(NULL)

  observeEvent(input$pca_upload, source_type('upload'))
  observeEvent(input$pca_id, source_type('catalogue'), ignoreInit = TRUE)
  observeEvent(input$pca_random, {
    updateNumericInput(session, 'pca_id', value = sample(n_shoes, 1))
    source_type('catalogue')
  })
  if (!is.null(selfcheck)) {
    lapply(seq_len(nrow(selfcheck)), function(i) {
      observeEvent(input[[paste0('pca_test_', i)]], {
        test_id(i)
        source_type('test')
      })
    })
  }

  # K: 슬라이더와 숫자 칸을 서로 맞춤
  observeEvent(input$pca_k, {
    if (!identical(as.integer(input$pca_k_num), as.integer(input$pca_k))) {
      updateNumericInput(session, 'pca_k_num', value = input$pca_k)
    }
  })
  observeEvent(input$pca_k_num, {
    v <- input$pca_k_num
    if (!is.na(v) && v >= 1 && v <= K_max && round(v) != input$pca_k) {
      updateSliderInput(session, 'pca_k', value = round(v))
    }
  })

  catalogue_id <- reactive({
    if (source_type() != 'catalogue') return(NULL)
    id <- input$pca_id
    validate(need(!is.na(id) && id >= 1 && id <= n_shoes,
                  paste0('Enter a catalogue number between 1 and ', n_shoes, '.')))
    as.integer(round(id))
  })

  selected_shoe <- reactive({
    if (source_type() == 'upload') {
      req(input$pca_upload)
      photo_to_pixels(input$pca_upload$datapath, input$pca_upload$name)
    } else if (source_type() == 'test') {
      selfcheck$pixels[[test_id()]]
    } else {
      read_catalogue_shoe(catalogue_id())
    }
  })

  # 정답 카테고리 (업로드한 사진은 모름)
  actual_category <- reactive({
    if (source_type() == 'catalogue') return(shoes_meta$category[catalogue_id()])
    if (source_type() == 'test') return(selfcheck$category[test_id()])
    NULL
  })

  output$pca_now <- renderUI({
    msg <- switch(source_type(),
      catalogue = paste0('Now showing: catalogue shoe #', catalogue_id(), ' (', actual_category(), ')'),
      upload    = paste0('Now showing: your photo (', input$pca_upload$name, ')'),
      test      = paste0('Now showing: test photo ', test_id(),
                         ' (not in the catalogue; the answer is ', actual_category(), ')'))
    div(class = 'pca-now', msg)
  })

  K <- reactive(as.integer(input$pca_k))

  # 효율: 신발이 바뀔 때 300개 점수를 한 번만 계산하고, 섹션마다 필요한 만큼 잘라 씀
  all_scores <- reactive(get_score(selected_shoe(), K_max))
  scores_K   <- reactive(all_scores()[1:K()])

  # 효율: 거리도 한 번만 계산해서 섹션 2, 4가 같이 사용
  distances <- reactive(all_distances(scores_K(), exclude = catalogue_id()))
  matches <- reactive({
    d <- distances()
    top <- order(d)[1:5]
    data.frame(id = top, category = shoes_meta$category[top], distance = d[top])
  })


  # ================= 2. 결과 =================

  output$pca_matches_plot <- renderPlot({
    m <- matches()
    ranks <- c('Best match', '2nd', '3rd', '4th', '5th')
    par(mfrow = c(1, 6), mar = c(1, 1, 5, 1))
    show_shoe(selected_shoe(), 'Your shoe')
    for (i in 1:5) {
      show_shoe(read_catalogue_shoe(m$id[i]),
                paste0(ranks[i], '\n#', m$id[i], ' ', m$category[i], '\nd = ', round(m$distance[i], 2)),
                highlight = (i == 1))
    }
  })

  # 예측 = best match의 카테고리 (P2 Prediction / 정답)
  output$pca_badges <- renderUI({
    predicted <- matches()$category[1]
    actual    <- actual_category()
    badges <- list(span(class = 'pca-badge', paste0('Predicted: ', predicted)))
    if (!is.null(actual)) {
      ok <- predicted == actual
      badges <- c(badges, list(
        span(class = 'pca-badge', paste0('Actual: ', actual)),
        span(class = paste('pca-badge', if (ok) 'pca-badge-ok' else 'pca-badge-no'),
             if (ok) 'Correct' else 'Wrong')))
    }
    div(class = 'pca-badges', badges)
  })

  # 업로드한 사진이 카탈로그와 많이 다르면 알려줌 (재구성 오차 비교)
  output$pca_photo_check <- renderUI({
    if (source_type() != 'upload') return(NULL)
    k <- K()
    my_error <- sum((selected_shoe() - rebuild_shoe(scores_K()))^2)
    catalogue_error <- shoe_pca$total_sq - cum_sq[, k]
    pct <- round(mean(catalogue_error < my_error) * 100)

    if (pct >= 95) {
      div(class = 'alert alert-warning mt-3',
          paste0('Photo check: PCA describes this photo worse than ', pct,
                 '% of catalogue shoes, so the matches may be less reliable. ',
                 'Try a plain white background, a side view, and the toe pointing left (see section 10).'))
    } else {
      p(class = 'pca-sub mt-2',
        paste0('Photo check: PCA describes this photo about as well as a typical catalogue shoe (worse than only ',
               pct, '% of them).'))
    }
  })

  output$pca_match_say <- renderText({
    paste0('We predict the category of the best match. Across all catalogue shoes, with K = ', K(),
           ' this prediction is right ', round(match_rate_at(K()) * 100), '% of the time (section 8).')
  })



  # ================= 3. eigenshoe란? =================

  # P2 Step 4는 min-max로 그려서 부호가 사라짐 → 회색 = 0, 흰색 = +, 검은색 = - 로 그림
  output$pca_eigen_plot <- renderPlot({
    par(mfrow = c(1, 5), mar = c(1, 1, 4.5, 1))
    for (j in 1:5) {
      show_signed(shoe_pca$rotation[, j],
                  paste0('Eigenshoe ', j, '\nvariance ', round(shoe_pca$sdev[j]^2, 1),
                         ' (', round(explained_var[j] * 100, 1), '%)'))
    }
  })

  output$pca_eigen_say <- renderText({
    paste0('Each eigenvector v_j has 4,096 numbers; folded back into 64 x 64 it is eigenshoe j. ',
           'Its eigenvalue lambda_j is the variance of the shoes along that direction, so sorting by lambda ',
           'puts the direction with the most variance first (eigenshoe 1: ', round(shoe_pca$sdev[1]^2, 1),
           ', ', round(explained_var[1] * 100, 1), '% of the total). Eigenshoes are at right angles to each other ',
           'and have length 1 (orthonormal). In R, prcomp() does all three steps for us; ',
           'it uses the SVD, which gives the same eigenvectors.')
  })

  # ================= 4. 사진 → 점수 (내적) =================

  # (내 신발 - 평균) · 고유신발1 을 그림으로: 픽셀끼리 곱해서 모두 더하면 점수
  output$pca_inner_plot <- renderPlot({
    difference <- selected_shoe() - shoe_pca$center
    eigenshoe  <- shoe_pca$rotation[, 1]
    product    <- difference * eigenshoe
    score      <- sum(product)

    layout(matrix(1:7, nrow = 1), widths = c(3, 0.8, 3, 0.8, 3, 1.2, 2.6))
    par(mar = c(1, 0.5, 3.5, 0.5))
    show_signed(difference, 'Your shoe - average')
    show_symbol('x')
    show_signed(eigenshoe, 'Eigenshoe 1')
    show_symbol('=')
    show_signed(product, 'Pixel by pixel')
    show_symbol('add\nall', cex = 1.5)
    show_symbol(paste0('score 1\n= ', round(score, 1)), cex = 1.9)
  })

  output$pca_scores_table <- renderTable({
    s <- scores_K()
    n_show <- min(length(s), 5)
    data.frame(PC = paste0('PC', 1:n_show), Score = round(s[1:n_show], 2),
               Meaning = ifelse(s[1:n_show] > 0, 'more like the + side', 'more like the - side'))
  })

  output$pca_decomp_plot <- renderPlot({
    s <- scores_K()
    k <- length(s)
    n_show <- min(3, k)

    # 그림 목록: 평균 + PC1 + PC2 + PC3 (+ ...) = 복원 vs 내 신발
    items <- list(list('img', shoe_pca$center, 'Average shoe'))
    for (j in 1:n_show) {
      items <- c(items,
                 list(list('sym', '+')),
                 list(list('signed', s[j] * shoe_pca$rotation[, j],
                           paste0(round(s[j], 1), ' x eigenshoe ', j))))
    }
    items <- c(items,
               list(list('sym', if (k > n_show) '+ ... =' else '=')),
               list(list('img', rebuild_shoe(s), paste0('Rebuilt, K = ', k))),
               list(list('sym', 'vs')),
               list(list('img', selected_shoe(), 'Your shoe')))

    widths <- sapply(items, function(it) if (it[[1]] == 'sym') 1.3 else 3)
    layout(matrix(seq_along(items), nrow = 1), widths = widths)
    par(mar = c(1, 0.5, 3, 0.5))
    for (it in items) {
      if (it[[1]] == 'img')    show_shoe(it[[2]], it[[3]])
      if (it[[1]] == 'signed') show_signed(it[[2]], it[[3]])
      if (it[[1]] == 'sym')    show_symbol(it[[2]])
    }
  })

  output$pca_decomp_say <- renderText({
    s <- scores_K()
    total <- sum((selected_shoe() - shoe_pca$center)^2)   # 내 신발이 평균과 다른 정도 전체
    kept  <- sum(s^2) / total                             # 그중 K개 점수가 설명하는 비율
    paste0('Score 1 = ', round(s[1], 1), ': ',
           if (s[1] > 0) 'your shoe is bright where eigenshoe 1 is white, ' else 'your shoe is dark where eigenshoe 1 is white, ',
           'so the products add up to a ', if (s[1] > 0) 'positive' else 'negative', ' number. ',
           'Putting the ', length(s), ' scores back gives the rebuilt shoe, which keeps ',
           round(kept * 100), '% of how your shoe differs from the average shoe.')
  })


  # ================= 5. 거리 =================

  output$pca_dist_bars <- renderPlot({
    s <- scores_K()
    n_show <- min(length(s), 10)
    best <- matches()$id[1]
    d <- distances()
    far <- which.max(replace(d, is.infinite(d), -1))

    labels <- c('Your shoe',
                paste0('Best match #', best, ' (d = ', round(d[best], 1), ')'),
                paste0('Farthest #', far, ' (d = ', round(d[far], 1), ')'))
    df <- data.frame(
      PC    = factor(rep(paste0('PC', 1:n_show), 3), levels = paste0('PC', 1:n_show)),
      score = c(s[1:n_show], shoe_pca$x[best, 1:n_show], shoe_pca$x[far, 1:n_show]),
      shoe  = factor(rep(labels, each = n_show), levels = labels)
    )
    ggplot(df, aes(x = PC, y = score, fill = shoe)) +
      geom_hline(yintercept = 0, color = 'grey60') +
      geom_col(position = position_dodge(0.8), width = 0.75) +
      scale_fill_manual(values = setNames(c('#222222', main_color, '#C8C8C8'), labels)) +
      labs(x = NULL, y = 'Score', fill = NULL) +
      pca_theme +
      theme(legend.position = 'top', legend.direction = 'vertical')
  })

  output$pca_map <- renderPlot({
    me  <- data.frame(PC1 = all_scores()[1], PC2 = all_scores()[2])
    top <- map_df[matches()$id, ]
    top$from_x <- me$PC1                 # 선의 시작점 = 내 신발
    top$from_y <- me$PC2
    ggplot(map_df, aes(x = PC1, y = PC2)) +
      geom_point(aes(color = Category), size = 1.1, alpha = 0.35) +
      geom_segment(data = top, aes(x = from_x, y = from_y, xend = PC1, yend = PC2),
                   color = main_color, linewidth = 0.8) +
      geom_point(data = top, aes(x = PC1, y = PC2), shape = 21, fill = main_color,
                 color = 'white', size = 3.5, stroke = 1) +
      geom_point(data = me, aes(x = PC1, y = PC2), shape = 23, fill = '#FFD43B',
                 color = 'black', stroke = 1.2, size = 6) +
      scale_color_manual(values = cat_colors) +
      labs(x = 'PC1', y = 'PC2', color = NULL) +
      pca_theme +
      theme(legend.position = 'top')
  })

  clicked_id <- reactiveVal(NULL)

  observeEvent(input$pca_map_click, {
    hit <- nearPoints(map_df, input$pca_map_click, xvar = 'PC1', yvar = 'PC2',
                      maxpoints = 1, threshold = 10)
    if (nrow(hit) > 0) clicked_id(hit$id)
  })

  output$pca_clicked_ui <- renderUI({
    if (is.null(clicked_id())) {
      return(p(class = 'pca-sub', 'Click any dot to see that shoe and its distance from yours.'))
    }
    id <- clicked_id()
    div(style = 'display:grid; grid-template-columns: 140px 1fr; gap: 12px; align-items: center;',
        plotOutput('pca_clicked_plot', height = '140px'),
        div(strong(paste0('#', id, ' ', shoes_meta$category[id])),
            p(paste0('d = ', round(distances()[id], 2), ' (rank ', sum(distances() < distances()[id]) + 1,
                     ' of ', n_shoes, ')')),
            actionButton('pca_use_clicked', 'Search with this shoe', class = 'btn-primary')))
  })

  output$pca_clicked_plot <- renderPlot({
    req(clicked_id())
    par(mar = c(0.5, 0.5, 0.5, 0.5))
    show_shoe(read_catalogue_shoe(clicked_id()))
  })

  observeEvent(input$pca_use_clicked, {
    updateNumericInput(session, 'pca_id', value = clicked_id())
    source_type('catalogue')
    showNotification(paste0('Now searching with shoe #', clicked_id(), '. Scroll up to see the matches.'))
  })

  output$pca_dist_say <- renderText({
    m <- matches()
    paste0('The best match #', m$id[1], ' has scores very close to yours on almost every PC, so d = ',
           round(m$distance[1], 2), ' is the smallest of all ', n_shoes, ' shoes. ',
           'The map shows only PC1 and PC2, but d uses all K = ', K(), ' scores, ',
           'so the closest dot on the map is not always the best match.')
  })


  # ================= 6. PC의 의미 =================

  # 평균 + c x sd x 고유신발 (c = -2 ~ +2)
  output$pca_morph_plot <- renderPlot({
    j <- as.integer(input$pca_pc)
    par(mfrow = c(1, 5), mar = c(1, 1, 3, 1))
    for (c_val in c(-2, -1, 0, 1, 2)) {
      shoe  <- shoe_pca$center + c_val * shoe_pca$sdev[j] * shoe_pca$rotation[, j]
      label <- if (c_val == 0) 'Average' else paste0(ifelse(c_val > 0, '+', ''), c_val, ' SD')
      show_shoe(shoe, label)
    }
  }) |> bindCache(input$pca_pc)   # 효율: 같은 PC면 저장된 그림 재사용

  output$pca_pc_box <- renderPlot({
    j <- as.integer(input$pca_pc)
    df <- data.frame(score = shoe_pca$x[, j], Category = shoes_meta$category)
    ggplot(df, aes(x = Category, y = score, fill = Category)) +
      geom_boxplot(alpha = 0.8, show.legend = FALSE, outlier.size = 0.6) +
      scale_fill_manual(values = cat_colors) +
      coord_flip() +
      labs(x = NULL, y = paste0('PC', j, ' score'), title = paste0('PC', j, ' score by category')) +
      pca_theme
  }) |> bindCache(input$pca_pc)

  output$pca_pc_say <- renderText({
    j <- as.integer(input$pca_pc)
    medians <- tapply(shoe_pca$x[, j], shoes_meta$category, median)
    low  <- names(which.min(medians))
    high <- names(which.max(medians))
    paste0('PC', j, ' explains ', round(explained_var[j] * 100, 1),
           '% of all differences between shoes. ', low, ' have the lowest PC', j, ' scores and ',
           high, ' the highest, so the pictures above go from a ', tolower(sub('s$', '', low)),
           '-like shape (-2 SD) to a ', tolower(sub('s$', '', high)), '-like shape (+2 SD). ',
           'Your shoe scores ', round(all_scores()[j], 1), ' on PC', j, '.',
           if (j <= 3) paste0(' Our reading of PC', j, ': ', pc_names[j], '.') else '')
  })


  # ================= 7. 왜 PC1부터 =================

  output$pca_strip_plot <- renderPlot({
    labels_df <- data.frame(direction = factor(direction_names, levels = direction_names),
                            label = paste0('variance = ', round(strip_var, 2)))
    ggplot(strip_df, aes(x = value, y = direction)) +
      geom_point(position = position_jitter(height = 0.22, width = 0, seed = 1),
                 color = main_color, alpha = 0.25, size = 1.2) +
      geom_text(data = labels_df, aes(x = max(strip_df$value), y = direction, label = label),
                hjust = 1, vjust = -2.2, size = 4.6, color = 'grey20') +
      labs(x = 'Score (where each shoe lands along that direction)', y = NULL) +
      pca_theme
  })

  output$pca_ends_plot <- renderPlot({
    low  <- which.min(shoe_pca$x[, 1])
    high <- which.max(shoe_pca$x[, 1])
    layout(matrix(1:3, nrow = 1), widths = c(3, 1.6, 3))
    par(mar = c(1, 0.5, 3, 0.5))
    show_shoe(read_catalogue_shoe(low),  paste0('Lowest PC1\n#', low))
    show_symbol('<---->', cex = 1.6)
    show_shoe(read_catalogue_shoe(high), paste0('Highest PC1\n#', high))
  })

  output$pca_strip_say <- renderText({
    ratio <- results$pc_var[1] / max(results$random_var)
    paste0('Seen from a random direction, all shoes land in almost the same spot, so they look alike. ',
           'Along PC1 they spread out the most: PC1 has ', round(ratio),
           ' times more variance than the best of 100 random directions. ',
           'The variance along PC1 (', round(strip_var[['PC1']], 2), ') is exactly its eigenvalue lambda_1 (',
           round(shoe_pca$sdev[1]^2, 2), '), and lambda_1 / sum of all lambdas = ',
           round(explained_var[1] * 100, 1), '% is the "explained variance" in section 8.')
  })


  # ================= 8. K 선택 =================

  # Self-check 사진 (카탈로그에 없는 사진) 몇 장 맞혔나
  test_correct <- reactive({
    if (is.null(selfcheck)) return(NULL)
    k <- K()
    predicted <- sapply(selfcheck$pixels, function(px) find_matches(get_score(px, k), n = 1)$category)
    sum(predicted == selfcheck$category)
  })

  output$pca_k_cards <- renderUI({
    k <- K()
    cards <- list(
      metric_card(paste0('Variance kept with K = ', k), paste0(round(cumulative_var[k] * 100, 1), '%')),
      metric_card('Best match has the same category', paste0(round(match_rate_at(k) * 100), '%')),
      metric_card('Numbers per shoe', paste0(k, ' instead of ', format(n_pixels, big.mark = ','))))
    if (!is.null(selfcheck)) {
      cards <- c(cards, list(metric_card('Test photos (not in catalogue)',
                                         paste0(test_correct(), ' of ', nrow(selfcheck), ' correct'))))
    }
    div(class = if (is.null(selfcheck)) 'pca-grid3' else 'pca-grid4', cards)
  })

  # 현재 K의 값을 그래프 위에 바로 표시 (마우스를 올리지 않아도 보이게)
  k_label <- function(x, y, text) {
    annotate('label', x = x, y = y, label = text, hjust = if (x > K_max * 0.6) 1.1 else -0.1,
             size = 4.3, fill = 'white', color = main_color, fontface = 'bold')
  }

  output$pca_cumvar_plot <- renderPlot({
    k <- K()
    df <- data.frame(K = 1:K_max, kept = cumulative_var[1:K_max] * 100)
    ggplot(df, aes(x = K, y = kept)) +
      geom_hline(yintercept = c(80, 90), linetype = 'dotted', color = 'grey50') +
      geom_line(color = main_color, linewidth = 1) +
      geom_vline(xintercept = k, linetype = 'dashed') +
      annotate('point', x = k, y = cumulative_var[k] * 100, size = 3, color = main_color) +
      k_label(k, cumulative_var[k] * 100, paste0('K = ', k, ': ', round(cumulative_var[k] * 100, 1), '%')) +
      labs(title = 'Variance kept', x = 'K', y = '%') +
      pca_theme
  })

  output$pca_error_plot <- renderPlot({
    k <- K()
    line_df <- data.frame(K = 1:K_max, left_out = (1 - cumulative_var[1:K_max]) * 100)
    dot_df  <- data.frame(K = results$K_grid, error = results$rebuild_err * 100)
    y_k <- (1 - cumulative_var[k]) * 100
    ggplot() +
      geom_line(data = line_df, aes(x = K, y = left_out), color = 'grey60', linewidth = 1) +
      geom_point(data = dot_df, aes(x = K, y = error), color = main_color, size = 2.5) +
      geom_vline(xintercept = k, linetype = 'dashed') +
      k_label(k, y_k, paste0('K = ', k, ': ', round(y_k, 1), '%')) +
      labs(title = 'Rebuild error',
           subtitle = 'dots: measured on rebuilt photos\nline: 100% - variance kept',
           x = 'K', y = '% of total') +
      pca_theme
  })

  output$pca_rate_plot <- renderPlot({
    k <- K()
    df <- data.frame(K = results$K_grid, rate = results$match_rate * 100)
    y_k <- match_rate_at(k) * 100
    ggplot(df, aes(x = K, y = rate)) +
      geom_hline(yintercept = results$pixel_rate * 100, linetype = 'dotted') +
      annotate('text', x = K_max, y = results$pixel_rate * 100, label = 'all pixels',
               hjust = 1, vjust = 1.5, size = 4) +
      geom_line(color = main_color, linewidth = 1) +
      geom_point(color = main_color, size = 2) +
      geom_vline(xintercept = k, linetype = 'dashed') +
      k_label(k, y_k, paste0('K = ', k, ': ', round(y_k), '%')) +
      labs(title = 'Best match same category', x = 'K', y = '%') +
      pca_theme
  })

  output$pca_k_say <- renderText({
    rec_rate   <- match_rate_at(rec_K)
    pixel_rate <- results$pixel_rate
    compare <- if (rec_rate >= pixel_rate) 'even better than' else 'almost as good as'
    paste0('Rebuild error is exactly the variance we leave out, so the dots sit on the line. ',
           'The match rate stops improving at about K = ', rec_K, ' (', round(rec_rate * 100), '%), ',
           'which is ', compare, ' comparing all ', format(n_pixels, big.mark = ','), ' pixels (',
           round(pixel_rate * 100), '%). Later PCs mostly add small details and noise, ',
           'so we use K = ', rec_K, ' by default.')
  })


  # ================= 9. K에 따라 바뀌는 best match =================

  K_compare <- sort(unique(c(3, 10, rec_K, K_max)))

  kmatch <- reactive({
    s <- all_scores()
    rows <- lapply(K_compare, function(k) find_matches(s[1:k], exclude = catalogue_id(), n = 1))
    cbind(K = K_compare, do.call(rbind, rows))
  })

  output$pca_kmatch_plot <- renderPlot({
    km <- kmatch()
    s  <- all_scores()
    n  <- nrow(km)
    par(mfrow = c(2, n + 1), mar = c(1, 1, 4.5, 1))

    # 위: 내 신발을 K개 PC로 본 모습
    show_shoe(selected_shoe(), 'Your shoe\n(original)')
    for (i in seq_len(n)) {
      k <- km$K[i]
      show_shoe(rebuild_shoe(s[1:k]),
                paste0('K = ', k, '\n(', round(cumulative_var[k] * 100), '% variance)'))
    }
    # 아래: 그 K에서의 best match를 똑같이 K개 PC로 본 모습
    show_symbol('Best match\nseen with\nK PCs', cex = 1.4)
    for (i in seq_len(n)) {
      k <- km$K[i]
      show_shoe(rebuild_shoe(shoe_pca$x[km$id[i], 1:k]),
                paste0('#', km$id[i], ' ', km$category[i], '\nd = ', round(km$distance[i], 2)),
                highlight = TRUE)
    }
  })

  output$pca_kmatch_say <- renderText({
    km <- kmatch()
    first <- km[1, ]
    paste0('With K = ', first$K, ', PCA keeps only ', round(cumulative_var[first$K] * 100),
           '% of the variance: your shoe and #', first$id, ' (', first$category,
           ') turn into almost the same blurry shape, so PCA sees them as close. ',
           'As K grows, details like the heel, laces and opening come back, and shoes that only shared ',
           'the rough shape move further away. ',
           'The distance between scores is exactly the distance between these rebuilt pictures, ',
           'because eigenshoes are at right angles to each other (orthonormal).')
  })


  # ================= 10. 한계 =================

  robust <- reactive({
    type <- input$pca_transform
    changed <- transform_shoe(selected_shoe(), type)
    list(
      changed  = changed,
      original = matches()[1, ],
      after    = find_matches(get_score(changed, K()), exclude = catalogue_id(), n = 1)
    )
  })

  output$pca_robust_plot <- renderPlot({
    r <- robust()
    par(mfrow = c(1, 4), mar = c(1, 1, 4.5, 1))
    show_shoe(selected_shoe(), 'Your shoe')
    show_shoe(read_catalogue_shoe(r$original$id),
              paste0('Best match\n#', r$original$id, ' ', r$original$category))
    show_shoe(r$changed, transform_labels[[input$pca_transform]])
    show_shoe(read_catalogue_shoe(r$after$id),
              paste0('Best match now\n#', r$after$id, ' ', r$after$category))
  })

  output$pca_robust_cards <- renderUI({
    type <- input$pca_transform
    div(class = 'pca-grid2', style = 'margin-top: 12px;',
        metric_card(paste0('All shoes, original photos (K = ', rec_K, ')'),
                    paste0(round(results$robust[['original']] * 100), '% same category')),
        metric_card(paste0('All shoes, ', tolower(transform_labels[[type]])),
                    paste0(round(results$robust[[type]] * 100), '% same category')))
  })

  output$pca_robust_say <- renderText({
    type <- input$pca_transform
    paste0('PCA compares pixel positions, not shapes. After "', tolower(transform_labels[[type]]),
           '", the best match keeps the same category ', round(results$robust[[type]] * 100),
           '% of the time instead of ', round(results$robust[['original']] * 100), '%. ',
           'That is why uploads work best when the photo looks like the catalogue: ',
           'plain white background, side view, toe pointing left.')
  })


  # ================= 11. 신발 디자인하기 =================

  # 슬라이더 값(SD 단위) x 표준편차 = 점수
  design_scores <- reactive({
    sapply(1:3, function(j) input[[paste0('pca_design_', j)]] * shoe_pca$sdev[j])
  })

  output$pca_design_plot <- renderPlot({
    s <- design_scores()
    m <- find_matches(s, n = 4)                  # 점수 3개로 거리 계산
    par(mfrow = c(1, 5), mar = c(1, 1, 4.5, 1))
    show_shoe(rebuild_shoe(s), 'Your design', highlight = TRUE)
    for (i in 1:4) {
      show_shoe(read_catalogue_shoe(m$id[i]),
                paste0('#', m$id[i], ' ', m$category[i], '\nd = ', round(m$distance[i], 2)))
    }
  })

  # 슬라이더 양 끝 그림: 평균 -/+ 2 x sd x 고유신발 (섹션 6 그림의 양 끝)
  lapply(1:3, function(j) {
    output[[paste0('pca_design_lo_', j)]] <- renderPlot({
      par(mar = c(0, 0, 0, 0))
      show_shoe(shoe_pca$center - 2 * shoe_pca$sdev[j] * shoe_pca$rotation[, j])
    })
    output[[paste0('pca_design_hi_', j)]] <- renderPlot({
      par(mar = c(0, 0, 0, 0))
      show_shoe(shoe_pca$center + 2 * shoe_pca$sdev[j] * shoe_pca$rotation[, j])
    })
  })

  observeEvent(input$pca_design_reset, {
    for (j in 1:3) updateSliderInput(session, paste0('pca_design_', j), value = 0)
  })

  # 지금 고른 신발의 점수에서 시작 (범위 -3 ~ +3 SD로 자름)
  observeEvent(input$pca_design_mine, {
    sd_units <- all_scores()[1:3] / shoe_pca$sdev[1:3]
    for (j in 1:3) {
      updateSliderInput(session, paste0('pca_design_', j),
                        value = round(min(max(sd_units[j], -3), 3), 1))
    }
  })

  output$pca_design_say <- renderText({
    m <- find_matches(design_scores(), n = 1)
    paste0('Each slider adds one eigenshoe to the average shoe, the same formula as in section 4. ',
           'The closest real shoe to your design is #', m$id, ' (', m$category, '). ',
           'With only three scores the design looks blurry, just like K = 3 in section 9: ',
           'the first PCs set the overall shape, and the details come from later PCs.')
  })


  # ================= 결론 =================

  output$pca_takeaways <- renderUI({
    rec_rate <- match_rate_at(rec_K)
    worst <- names(which.min(results$robust[c('flip', 'shift', 'dark')]))
    tags$ol(
      tags$li(paste0(rec_K, ' scores per shoe keep ', round(cumulative_var[rec_K] * 100),
                     '% of the variance and find a same-category best match ',
                     round(rec_rate * 100), '% of the time (all ', format(n_pixels, big.mark = ','), ' pixels: ',
                     round(results$pixel_rate * 100), '%).')),
      tags$li(paste0('PC1 is the direction where shoes differ the most (', round(explained_var[1] * 100, 1),
                     '% of the variance, ', round(results$pc_var[1] / max(results$random_var)),
                     ' times a random direction).')),
      tags$li('Few PCs compare only the rough shape, so different kinds of shoes can look alike; more PCs bring back the details.'),
      tags$li(paste0('PCA works on pixel positions, so photos must be taken like the catalogue. "',
                     transform_labels[[worst]], '" drops the match rate to ',
                     round(results$robust[[worst]] * 100), '%.'))
    )
  })
}
