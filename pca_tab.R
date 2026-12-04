# =====================================================================
# pca_tab.R  —  Project 3 PCA 탭: "Design your shoe"
#
# 한 줄 요약: 출발 신발의 점수에서 PC1~PC3를 슬라이더로 바꾸고,
#             그 점수와 가장 가까운 실제 신발 5개를 찾는다.
#
# 데이터 흐름 (서버):
#   start (출발 신발의 점수 300개)
#     → design (PC1~3만 슬라이더만큼 바꾼 점수)
#     → distances (모든 신발까지의 거리)  → top5
#
# 파일 구성:
#   0 데이터 읽기    1 도우미 함수    (디자인 CSS)    2 화면(UI)    3 서버
#   필요한 파일: shoes_meta.csv, shoe_pca_model.rds, shoe_images.rds, pca_results.rds,
#                selfcheck/ (없으면 테스트 사진 버튼만 빠짐)
# =====================================================================
library(shiny)
library(bslib)
library(ggplot2)
library(png)
library(jpeg)


# =====================================================================
# 0. 데이터 읽기 (앱이 켜질 때 한 번만)
# =====================================================================
shoe_pca    <- readRDS('shoe_pca_model.rds')   # prcomp 결과 (PC 300개)
results     <- readRDS('pca_results.rds')      # prep_pca.R에서 2000장으로 미리 계산한 값
shoe_images <- readRDS('shoe_images.rds')      # 사진 2000장 (행 = 신발, 0~255)
shoes_meta  <- read.csv('shoes_meta.csv')

n_shoes <- nrow(shoe_pca$x)   # 2000
K_max   <- ncol(shoe_pca$x)   # 300
rec_K   <- results$rec_K      # 추천 K

explained_var  <- shoe_pca$sdev^2 / sum(shoe_pca$sdev^2)   # 고유값 / 전체 = 설명 비율
cumulative_var <- cumsum(explained_var)

cat_colors <- c('Boots' = '#D55E00', 'Sandals' = '#E69F00', 'Shoes' = '#0072B2', 'Slippers' = '#CC79A7')
main_color <- '#5B3A9E'
pca_theme  <- theme_minimal(base_size = 14) +
  theme(plot.title = element_text(face = 'bold', size = 15),
        plot.subtitle = element_text(color = 'grey40', size = 11),
        panel.grid.minor = element_blank())

# 그림을 보고 우리가 붙인 PC 이름 (PCA가 정한 이름이 아님)
pc_names <- c('tall and light  <->  low and dark',
              'low and flat  <->  tall with a dark top',
              'dark ankle shoe  <->  light sneaker')

transform_labels <- c(flip = 'Flip left-right', shift = 'Shift 5 px right', dark = 'Make darker')

# 카테고리별 평균 점수 (출발점 버튼용)
cat_means <- lapply(names(cat_colors), function(ct) colMeans(shoe_pca$x[shoes_meta$category == ct, ]))
names(cat_means) <- names(cat_colors)

# 점수 지도용 표
map_df <- data.frame(id = 1:n_shoes, PC1 = shoe_pca$x[, 1], PC2 = shoe_pca$x[, 2],
                     Category = shoes_meta$category)

# "Why PC1 comes first" 그래프용: PC1, PC2, PC3 점수
strip_df <- data.frame(direction = factor(rep(c('PC3', 'PC2', 'PC1'), each = n_shoes), levels = c('PC3', 'PC2', 'PC1')),
                       value     = c(shoe_pca$x[, 3], shoe_pca$x[, 2], shoe_pca$x[, 1]))
strip_var <- tapply(strip_df$value, strip_df$direction, var)


# =====================================================================
# 1. 도우미 함수
# =====================================================================

# ---- PCA 계산 (핵심 4개) ----
# 점수: score_j = (사진 - 평균) · 고유신발_j
get_score <- function(pixels, K) {
  as.vector(crossprod(shoe_pca$rotation[, 1:K, drop = FALSE], pixels - shoe_pca$center))
}

# 복원: 평균 + sum(점수_j x 고유신발_j)
rebuild_shoe <- function(scores) {
  K <- length(scores)
  shoe_pca$center + as.vector(shoe_pca$rotation[, 1:K, drop = FALSE] %*% scores)
}

# 거리: 모든 신발까지 sqrt( sum (내 점수 - 신발 점수)^2 )
all_distances <- function(scores, exclude = NULL) {
  K <- length(scores)
  d <- sqrt(colSums((t(shoe_pca$x[, 1:K, drop = FALSE]) - scores)^2))
  if (!is.null(exclude)) d[exclude] <- Inf    # 출발 신발 자신은 제외
  d
}

# 거리가 가장 작은 신발 n개
top_shoes <- function(d, n = 5) {
  top <- order(d)[1:n]
  data.frame(id = top, category = shoes_meta$category[top], distance = d[top])
}
find_matches <- function(scores, exclude = NULL, n = 5) top_shoes(all_distances(scores, exclude), n)

# PC j 방향으로 c SD만큼 움직인 신발: 평균 + c x 표준편차 x 고유신발
pc_shoe <- function(j, c) shoe_pca$center + c * shoe_pca$sdev[j] * shoe_pca$rotation[, j]

# ---- 일치율 (prep에서 계산한 K 사이 값은 이어서 추정 → "~" 표시) ----
match_rate_at <- function(K) approx(results$K_grid, results$match_rate, xout = K, rule = 2)$y
rate_text <- function(K) paste0(if (K %in% results$K_grid) '' else '~', round(match_rate_at(K) * 100), '%')

# ---- 사진 ----
read_catalogue_shoe <- function(id) as.integer(shoe_images[id, ]) / 255

transform_shoe <- function(pixels, type) {
  m <- matrix(pixels, 64, 64)                           # [세로, 가로]
  m <- switch(type, flip  = m[, 64:1],                  # 좌우 반전
                    shift = cbind(matrix(1, 64, 5), m[, 1:59]),   # 오른쪽으로 5픽셀 (빈 곳은 흰색)
                    dark  = m * 0.8)                    # 어둡게
  as.vector(m)
}

# 업로드 사진 → 카탈로그와 같은 64x64 흑백
photo_to_pixels <- function(path, name = path) {
  img <- if (tolower(tools::file_ext(name)) == 'png') readPNG(path) else readJPEG(path)
  if (length(dim(img)) == 3) {                          # 컬러 → 흑백 (투명한 곳은 흰색)
    n_ch <- dim(img)[3]
    gray <- if (n_ch >= 3) 0.299 * img[, , 1] + 0.587 * img[, , 2] + 0.114 * img[, , 3] else img[, , 1]
    if (n_ch %in% c(2, 4)) gray <- gray * img[, , n_ch] + (1 - img[, , n_ch])
    img <- gray
  }
  h <- nrow(img); w <- ncol(img); s <- max(h, w)        # 흰 여백으로 정사각형
  square <- matrix(1, s, s)
  square[(s - h) %/% 2 + 1:h, (s - w) %/% 2 + 1:w] <- img
  if (s < 64) {                                         # 아주 작은 사진은 늘리기
    idx <- ceiling(1:64 * s / 64)
    return(as.vector(square[idx, idx]))
  }
  A <- outer(1:64, ceiling(1:s * 64 / s), '==') * 1     # 64칸으로 나눠 평균
  A <- A / rowSums(A)
  as.vector(A %*% square %*% t(A))
}

# ---- 그림 그리기 ----
show_shoe <- function(pixels, title = '', highlight = FALSE, cex = 1.2) {
  plot(as.raster(matrix(pmin(pmax(pixels, 0), 1), 64, 64)))
  if (highlight) rect(0, 0, 64, 64, border = main_color, lwd = 4)
  title(main = title, cex.main = cex, font.main = 2, col.main = '#222222')
}

# +/- 값 그림: 회색 = 0, 흰색 = +, 검은색 = - (전부 0이면 회색)
show_signed <- function(values, title = '', cex = 1.2) {
  scale <- max(abs(values))
  show_shoe(0.5 + if (scale < 1e-9) 0 * values else values / (2 * scale), title, cex = cex)
}

show_symbol <- function(symbol, cex = 2) {
  plot.new()
  text(0.5, 0.5, symbol, cex = cex, col = 'grey30')
}

# ---- 화면 조각 ----
metric_card <- function(label, value) {
  div(class = 'pca-metric', div(class = 'pca-metric-label', label), div(class = 'pca-metric-value', value))
}
pca_say <- function(id) div(class = 'pca-say', textOutput(id, inline = TRUE))
pca_step <- function(title, tex, plot_id, note) {        # How it works 한 단계
  div(class = 'pca-step',
      div(div(class = 'pca-step-title', title), div(class = 'pca-step-formula', p(tex)), p(class = 'pca-sub', note)),
      plotOutput(plot_id, height = '150px'))
}

# ---- 교수님 테스트 사진 (카탈로그에 없는 사진) ----
selfcheck <- NULL
if (file.exists('selfcheck/labels.csv')) {
  selfcheck <- read.csv('selfcheck/labels.csv')
  selfcheck$pixels <- lapply(file.path('selfcheck', selfcheck$photo), photo_to_pixels)
}


# =====================================================================
# 디자인 (CSS): 화면 모양만 정함. PCA 계산과는 관계없음
# =====================================================================
pca_css <- paste(
  # ---- 전체 틀 ----
  '.pca-main { max-width: 1150px; margin: 0 auto; padding: 8px 0 40px; font-size: 15.5px; line-height: 1.55; color: #222; }
.pca-card { border: 1px solid #e4e6ea; border-radius: 14px; padding: 18px 22px; margin-bottom: 16px; background: #fff; }
.pca-hero { background: #F6F3FC; border-color: #E4DAF4; }
.pca-hero h2 { font-size: 1.8rem; font-weight: 800; margin-bottom: 4px; }
.pca-main .accordion-button { font-weight: 800; font-size: 1.05rem; }
.pca-main ol li { margin-bottom: 4px; }',
  # ---- 위쪽 카드: 왼쪽 조작 4 : 오른쪽 결과 6 ----
  '.pca-studio { display: grid; grid-template-columns: minmax(0, 4fr) minmax(0, 6fr); gap: 24px; }
.pca-studio > .pca-side { border-right: 1px solid #eee; padding-right: 20px; }
.pca-side h6 { font-weight: 800; margin: 10px 0 6px; color: #3A2470; }
.pca-side .form-group, .pca-side .shiny-input-container { margin-bottom: 6px; }
.pca-side .shiny-file-input-progress { display: none; }
.pca-btn-grid { display: grid; grid-template-columns: 1fr 1fr; gap: 6px; }
.pca-btn-grid .btn, .pca-btn-row .btn { font-size: 13px; padding: 4px 8px; }
.pca-btn-row { display: flex; gap: 6px; align-items: flex-end; }
.pca-btn-row .shiny-input-container, .pca-btn-row .form-group { flex: 1; margin-bottom: 0; }
.pca-now { margin: 8px 0; padding: 6px 10px; background: #F4F0FB; border-radius: 8px; font-weight: 700; font-size: 13.5px; color: #3A2470; }
.pca-slider-label { font-weight: 700; font-size: 13px; margin-top: 6px; }
.pca-slider-label small { font-weight: 400; color: #666; }
.pca-slider { display: grid; grid-template-columns: 34px 1fr 34px; gap: 6px; align-items: center; }
.pca-slider .irs-min, .pca-slider .irs-max { display: none; }
.pca-krow { display: grid; grid-template-columns: 1fr 78px; gap: 8px; align-items: center; }
.pca-krow .shiny-input-container { margin-bottom: 0; }
.pca-badges { display: flex; gap: 8px; flex-wrap: wrap; align-items: center; margin-top: 4px; }
.pca-badge { padding: 4px 12px; border-radius: 999px; font-weight: 700; font-size: 14px; background: #F4F0FB; color: #3A2470; }',
  # ---- 글 상자 ----
  '.pca-sub { color: #555; font-size: 14.5px; margin-bottom: 8px; }
.pca-say { background: #F4F0FB; color: #3A2470; border-left: 4px solid #5B3A9E; padding: 8px 12px; margin-top: 10px; font-size: 14.5px; }
.pca-note { margin-top: 10px; padding: 8px 12px; background: #FFF8E6; border: 1px solid #F3E2B3; border-radius: 10px; color: #5C4813; font-size: 14px; }',
  # ---- How it works 단계: 왼쪽 수식 1 : 오른쪽 그림 2.6 ----
  '.pca-steps { display: grid; gap: 12px; margin-top: 14px; }
.pca-step { display: grid; grid-template-columns: minmax(0, 1fr) minmax(0, 2.6fr); gap: 16px; align-items: center;
            border: 1px solid #eee; border-radius: 10px; padding: 12px 14px; background: #FCFCFD; }
.pca-step-title { font-weight: 800; font-size: 15.5px; }
.pca-step-formula { font-size: 18px; overflow-x: auto; overflow-y: hidden; }
.pca-step p { margin-bottom: 0; }
.pca-step .pca-sub { font-size: 13px; margin: 0; }',
  # ---- 칸 나누기, 숫자 카드 ----
  '.pca-grid2 { display: grid; grid-template-columns: 1fr 1fr; gap: 16px; align-items: start; }
.pca-grid3 { display: grid; grid-template-columns: repeat(3, 1fr); gap: 12px; }
.pca-grid4 { display: grid; grid-template-columns: repeat(4, 1fr); gap: 10px; }
.pca-metric { background: #F5F6F8; border-radius: 10px; padding: 8px 12px; }
.pca-metric-label { font-size: 13px; color: #555; }
.pca-metric-value { font-size: 21px; font-weight: 800; color: #5B3A9E; }',
  # ---- 동그란 선택 버튼 (PC1/PC2/PC3, Flip/Shift/Darker) ----
  '.pca-pills .shiny-options-group { display: flex; gap: 6px; flex-wrap: wrap; }
.pca-pills label.radio-inline { padding: 0; margin: 0; }
.pca-pills input[type=radio] { position: absolute; opacity: 0; }
.pca-pills input[type=radio] + span { display: inline-block; padding: 4px 14px; border: 1px solid #c9cfd8; border-radius: 999px;
                                      cursor: pointer; font-weight: 600; font-size: 14px; }
.pca-pills input[type=radio]:checked + span { background: #5B3A9E; color: #fff; border-color: #5B3A9E; }'
)

# =====================================================================
# 2. 화면 (UI)
# =====================================================================

# ---- 위쪽 왼쪽: 조작 ----
pca_controls <- div(
  class = 'pca-side',

  h6('1. Start from'),
  div(class = 'pca-btn-grid',
      actionButton('pca_start_avg', 'Average shoe'),
      lapply(names(cat_colors), function(ct) actionButton(paste0('pca_start_', ct), paste('Average', tolower(ct)))),
      actionButton('pca_random', 'Random shoe', icon = icon('shuffle'))),
  div(class = 'pca-btn-row', style = 'margin-top: 6px;',
      numericInput('pca_id', NULL, value = 1, min = 1, max = n_shoes),
      actionButton('pca_use_id', 'Use #'),
      fileInput('pca_upload', NULL, buttonLabel = 'My photo', placeholder = '', accept = c('.png', '.jpg', '.jpeg'))),
  if (!is.null(selfcheck))
    div(class = 'pca-btn-row',
        span(style = 'font-size: 13px; align-self: center;', 'Test photo'),
        lapply(1:nrow(selfcheck), function(i) actionButton(paste0('pca_test_', i), as.character(i)))),
  uiOutput('pca_now'),

  h6('2. Adjust'),
  lapply(1:3, function(j) {
    div(div(class = 'pca-slider-label', paste0('PC', j, ' (', round(explained_var[j] * 100, 1), '%) '), tags$small(pc_names[j])),
        div(class = 'pca-slider',
            plotOutput(paste0('pca_lo_', j), height = '34px', width = '34px'),
            sliderInput(paste0('pca_s_', j), NULL, min = -3, max = 3, value = 0, step = 0.1, ticks = FALSE, width = '100%'),
            plotOutput(paste0('pca_hi_', j), height = '34px', width = '34px')))
  }),
  actionButton('pca_undo', 'Undo my changes', class = 'btn-sm'),

  h6('3. Detail (K)'),
  div(class = 'pca-krow',
      sliderInput('pca_k', NULL, min = 1, max = K_max, value = rec_K, step = 1, width = '100%'),
      numericInput('pca_k_num', NULL, value = rec_K, min = 1, max = K_max, width = '80px')),
  p(class = 'pca-sub', style = 'font-size: 12.5px; margin: 0;',
    paste0('Scores used to compare shoes. K = ', rec_K, ' is the smallest K that matches about as well as any K (panel C).'))
)

# ---- 위쪽 오른쪽: 결과 ----
pca_results_ui <- div(
  plotOutput('pca_design_plot', height = '210px'),
  uiOutput('pca_badges'),
  uiOutput('pca_photo_check'),
  h6('Most similar real shoes', style = 'font-weight: 800; margin: 10px 0 0;'),
  plotOutput('pca_top5_plot', height = '150px')
)

# ---- 아래: 설명 패널 A~D ----
panel_A <- accordion_panel(
  'A. How it works',
  p(class = 'pca-sub',
    'Every shoe is a point, placed by its scores. Your design is the yellow diamond: the PC1 slider moves it ',
    'left and right, the PC2 slider up and down. The lines go to the 5 closest real shoes.'),
  plotOutput('pca_map', height = '420px', click = 'pca_map_click'),
  uiOutput('pca_clicked_ui'),
  pca_say('pca_dist_say'),
  div(class = 'pca-steps',
      pca_step('1. Eigenshoes', '$$S\\,\\mathbf{v}_j = \\lambda_j \\mathbf{v}_j$$', 'pca_eigen_plot',
               'Take every shoe minus the average, find the directions where the 2,000 shoes spread out most.'),
      pca_step('2. Scores', '$$\\text{score}_j = (\\mathbf{x} - \\bar{\\mathbf{x}}) \\cdot \\mathbf{v}_j$$', 'pca_inner_plot',
               'Multiply pixel by pixel and add up. The sum is where your design sits on the PC1 axis of the map.'),
      pca_step('3. Rebuild', '$$\\hat{\\mathbf{x}} = \\bar{\\mathbf{x}} + \\textstyle\\sum_j \\text{score}_j \\mathbf{v}_j$$', 'pca_decomp_plot',
               'The sliders set the scores. Average + score x eigenshoe, added up = your design.'),
      pca_step('4. Distance', '$$d = \\sqrt{\\textstyle\\sum_{j=1}^{K} (a_j - b_j)^2}$$', 'pca_dist_plot',
               'a = your design, b = a real shoe (scores). Difference on each PC, squared, added up, square root. The smallest d is the best match.'))
)

panel_B <- accordion_panel(
  'B. What each PC means',
  div(class = 'pca-pills',
      radioButtons('pca_pc', NULL, inline = TRUE, choiceValues = 1:3,
                   choiceNames = paste0('PC', 1:3, ' (', round(explained_var[1:3] * 100, 1), '%)'))),
  div(class = 'pca-grid2',
      plotOutput('pca_morph_plot', height = '120px'),
      plotOutput('pca_pc_box', height = '180px')),
  pca_say('pca_pc_say'),
  div(class = 'pca-note',
      strong('A PC is not one clean feature. '),
      'PCA looks for the largest pixel variance, not for height or width. ',
      'Features that change together end up in one PC: PC1 changes height and brightness at the same time. ',
      'The PC names are our reading of the pictures.')
)

panel_C <- accordion_panel(
  'C. Choosing K',
  uiOutput('pca_k_cards'),
  div(class = 'pca-grid3', style = 'margin-top: 10px;',
      plotOutput('pca_cumvar_plot', height = '220px', click = 'pca_kclick_1'),
      plotOutput('pca_error_plot',  height = '220px', click = 'pca_kclick_2'),
      plotOutput('pca_rate_plot',   height = '220px', click = 'pca_kclick_3')),
  p(class = 'pca-sub', style = 'margin-top: 4px;', 'Click any point on a line to see its value on all three charts.'),
  pca_say('pca_k_say'),
  p(class = 'pca-sub', style = 'margin-top: 6px;',
    'Note: the eigenshoes were found from the same 2,000 shoes we search, so the match rate is slightly optimistic. ',
    'The test photos were never used to find the eigenshoes.'),
  div(class = 'pca-grid2', style = 'margin-top: 12px;',
      div(strong('Why PC1 comes first'), plotOutput('pca_strip_plot', height = '200px'),
          p(class = 'pca-sub', 'Shoes spread out most on PC1, then PC2, then PC3. The spread (variance) is each eigenvalue, so PCA sorts PCs by it.')),
      div(strong('Your design, searched with different K'), plotOutput('pca_kmatch_plot', height = '250px'),
          p(class = 'pca-sub', 'Top: your design rebuilt with K PCs. Bottom: best match for that K. With few PCs, only the rough shape is compared.')))
)

panel_D <- accordion_panel(
  'D. Where PCA struggles',
  div(class = 'pca-pills',
      radioButtons('pca_transform', NULL, inline = TRUE,
                   choiceNames = unname(transform_labels), choiceValues = names(transform_labels))),
  plotOutput('pca_robust_plot', height = '180px'),
  uiOutput('pca_robust_cards'),
  pca_say('pca_robust_say')
)

# ---- 전체 ----
pca_ui <- nav_panel(
  'PCA',
  withMathJax(),
  tags$style(HTML(pca_css)),
  div(class = 'pca-main',
      div(class = 'pca-card pca-hero',
          h2('Design your shoe'),
          p(class = 'pca-sub', style = 'font-size: 15.5px; color: #333; margin: 0;',
            'Not sure which shoe you want? Start from something close, move the sliders until it looks right, ',
            'and we find the most similar of 2,000 real shoes. PCA turns every shoe into a few scores, ',
            'so a design is just a set of scores.')),
      div(class = 'pca-card pca-studio', pca_controls, pca_results_ui),
      accordion(id = 'pca_panels', open = 'A. How it works', multiple = TRUE, panel_A, panel_B, panel_C, panel_D),
      div(class = 'pca-card', style = 'margin-top: 16px;', strong('Takeaways'), uiOutput('pca_takeaways')))
)


# =====================================================================
# 3. 서버
# =====================================================================
pca_server <- function(input, output, session) {

  # -------------------------------------------------------------------
  # 3-1. 출발 신발 (start)
  # -------------------------------------------------------------------
  # 출발점 = 점수 300개 + (있으면) 원본 사진, 카탈로그 번호, 정답 카테고리
  make_start <- function(key, label, scores, id = NULL, pixels = NULL, actual = NULL) {
    list(key = key, label = label, scores = scores, id = id, pixels = pixels, actual = actual)
  }
  start <- reactiveVal(make_start('avg', 'Average shoe', rep(0, K_max)))

  # 출발점에서 슬라이더가 놓일 위치 (0.1 SD 단위, -3 ~ +3)
  # unname: 점수에 붙은 이름(PC1, PC2...)을 떼야 슬라이더가 숫자로 읽음
  slider_position <- function(scores) unname(round(pmin(pmax(scores[1:3] / shoe_pca$sdev[1:3], -3), 3), 1))
  start_slider    <- reactive(slider_position(start()$scores))

  # 출발점을 바꾸면 슬라이더도 그 신발 위치로
  set_start <- function(s) {
    start(s)
    pos <- slider_position(s$scores)
    for (j in 1:3) updateSliderInput(session, paste0('pca_s_', j), value = pos[j])
  }
  start_catalogue <- function(id) {
    set_start(make_start(paste0('c', id), paste0('Catalogue shoe #', id, ' (', shoes_meta$category[id], ')'),
                         shoe_pca$x[id, ], id = id, pixels = read_catalogue_shoe(id), actual = shoes_meta$category[id]))
  }
  start_photo <- function(key, label, pixels, actual = NULL) {
    set_start(make_start(key, label, get_score(pixels, K_max), pixels = pixels, actual = actual))
  }

  # 버튼마다 출발점 정하기
  observeEvent(input$pca_start_avg, set_start(make_start('avg', 'Average shoe', rep(0, K_max))))
  lapply(names(cat_colors), function(ct) {
    observeEvent(input[[paste0('pca_start_', ct)]],
                 set_start(make_start(paste0('cat', ct), paste('Average', tolower(ct)), cat_means[[ct]])))
  })
  observeEvent(input$pca_use_id, {
    id <- input$pca_id
    if (!is.na(id) && id >= 1 && id <= n_shoes) start_catalogue(round(id))
  })
  observeEvent(input$pca_random, {
    id <- sample(n_shoes, 1)
    updateNumericInput(session, 'pca_id', value = id)
    start_catalogue(id)
  })
  observeEvent(input$pca_upload, {
    start_photo(paste0('u', input$pca_upload$datapath), paste0('My photo (', input$pca_upload$name, ')'),
                photo_to_pixels(input$pca_upload$datapath, input$pca_upload$name))
  })
  if (!is.null(selfcheck)) {
    lapply(1:nrow(selfcheck), function(i) {
      observeEvent(input[[paste0('pca_test_', i)]],
                   start_photo(paste0('t', i), paste0('Test photo ', i, ' (not in catalogue)'),
                               selfcheck$pixels[[i]], selfcheck$category[i]))
    })
  }
  observeEvent(input$pca_undo, set_start(start()))

  output$pca_now <- renderUI(div(class = 'pca-now', paste('Start:', start()$label)))

  # -------------------------------------------------------------------
  # 3-2. K (슬라이더 ↔ 숫자 칸 연동)
  # -------------------------------------------------------------------
  observeEvent(input$pca_k, {
    if (!identical(as.integer(input$pca_k_num), as.integer(input$pca_k)))
      updateNumericInput(session, 'pca_k_num', value = input$pca_k)
  })
  observeEvent(input$pca_k_num, {
    v <- input$pca_k_num
    if (!is.na(v) && v >= 1 && v <= K_max && round(v) != input$pca_k)
      updateSliderInput(session, 'pca_k', value = round(v))
  })

  # 효율: 슬라이더를 끄는 동안 계속 다시 그리지 않도록, 멈춘 뒤에 반영
  K         <- debounce(reactive(as.integer(input$pca_k)), 400)
  slider_sd <- debounce(reactive(sapply(1:3, function(j) input[[paste0('pca_s_', j)]])), 300)

  # -------------------------------------------------------------------
  # 3-3. 디자인 → 거리 → Top 5
  # -------------------------------------------------------------------
  # 디자인 = 출발 점수 + 슬라이더를 움직인 만큼 (PC4 이후는 출발 신발 그대로)
  design_full <- reactive({
    s <- start()$scores
    s[1:3] <- s[1:3] + (slider_sd() - start_slider()) * shoe_pca$sdev[1:3]
    s
  })
  design_K      <- reactive(design_full()[1:K()])
  design_pixels <- reactive(rebuild_shoe(design_K()))
  start_rebuilt <- reactive(rebuild_shoe(start()$scores[1:K()]))   # 출발 신발을 같은 K로 본 모습

  distances <- reactive(all_distances(design_K(), exclude = start()$id))
  matches   <- reactive(top_shoes(distances()))

  # 효율: 같은 디자인이면 그린 그림을 다시 쓰기 위한 이름표
  design_key <- reactive(paste(start()$key, paste(slider_sd(), collapse = '_'), K()))

  # -------------------------------------------------------------------
  # 3-4. 위쪽 카드: 조작 + 결과
  # -------------------------------------------------------------------
  # 슬라이더 양 끝 그림 (-2 SD, +2 SD)
  lapply(1:3, function(j) {
    output[[paste0('pca_lo_', j)]] <- renderPlot({ par(mar = rep(0, 4)); show_shoe(pc_shoe(j, -2)) }) |> bindCache('lo', j)
    output[[paste0('pca_hi_', j)]] <- renderPlot({ par(mar = rep(0, 4)); show_shoe(pc_shoe(j,  2)) }) |> bindCache('hi', j)
  })

  # Start | Your design | What changed
  output$pca_design_plot <- renderPlot({
    s <- start()
    par(mfrow = c(1, 3), mar = c(0.5, 1.5, 3, 1.5))
    show_shoe(if (!is.null(s$pixels)) s$pixels else start_rebuilt(), 'Start', cex = 1.3)
    show_shoe(design_pixels(), 'Your design', highlight = TRUE, cex = 1.3)
    show_signed(design_pixels() - start_rebuilt(), 'What changed', cex = 1.3)
  }) |> bindCache(design_key())

  output$pca_top5_plot <- renderPlot({
    m <- matches()
    par(mfrow = c(1, 5), mar = c(0.5, 0.5, 3.5, 0.5))
    for (i in 1:5) {
      show_shoe(read_catalogue_shoe(m$id[i]), paste0('#', m$id[i], ' ', m$category[i], '\nd = ', round(m$distance[i], 2)),
                highlight = (i == 1), cex = 1)
    }
  }) |> bindCache(design_key())

  output$pca_badges <- renderUI({
    changed <- round(slider_sd() - start_slider(), 1)
    moves   <- which(abs(changed) >= 0.1)
    div(class = 'pca-badges',
        span(class = 'pca-badge', paste0('Looks like: ', matches()$category[1])),
        if (!is.null(start()$actual)) span(class = 'pca-badge', paste0('Start shoe is: ', start()$actual)),
        span(class = 'pca-sub', style = 'margin: 0;',
             if (length(moves) == 0) 'No changes yet: move a slider to change the design.'
             else paste0('Changed: ', paste0('PC', moves, ' ', ifelse(changed[moves] > 0, '+', ''),
                                             changed[moves], ' SD', collapse = ', '))))
  })

  # 업로드/테스트 사진이 카탈로그보다 PCA로 설명하기 어려우면 알려줌 (재구성 오차 비교)
  output$pca_photo_check <- renderUI({
    s <- start()
    if (is.null(s$pixels) || !is.null(s$id)) return(NULL)
    my_error        <- sum((s$pixels - rebuild_shoe(s$scores[1:K()]))^2)
    catalogue_error <- shoe_pca$total_sq - rowSums(shoe_pca$x[, 1:K(), drop = FALSE]^2)
    pct <- round(mean(catalogue_error < my_error) * 100)
    if (pct >= 95) div(class = 'pca-note', paste0('This photo is harder for PCA than ', pct, '% of catalogue shoes. ',
                                                  'Try a white background, a side view and the toe pointing left (panel D).'))
  })

  # -------------------------------------------------------------------
  # 3-5. 패널 A: How it works
  # -------------------------------------------------------------------
  # 메인 그래프: 점수 지도 (노란 다이아몬드 = 내 디자인, 선 = Top 5)
  output$pca_map <- renderPlot({
    me  <- design_full()[1:2]
    st  <- start()$scores[1:2]
    top <- map_df[matches()$id, ]
    p <- ggplot(map_df, aes(x = PC1, y = PC2)) +
      geom_point(aes(color = Category), size = 1.2, alpha = 0.4) +
      geom_segment(data = top, aes(xend = me[1], yend = me[2]), color = main_color, linewidth = 0.8) +
      geom_point(data = top, shape = 21, fill = main_color, color = 'white', size = 3.5, stroke = 1)
    if (any(abs(slider_sd()[1:2] - start_slider()[1:2]) >= 0.1)) {   # 출발점에서 움직였으면 출발점 → 디자인 화살표
      p <- p + annotate('point', x = st[1], y = st[2], shape = 21, fill = 'white', color = 'black', size = 4, stroke = 1.2) +
        annotate('segment', x = st[1], y = st[2], xend = me[1], yend = me[2],
                 linetype = 'dashed', color = 'grey30', arrow = grid::arrow(length = grid::unit(0.25, 'cm')))
    }
    p + annotate('point', x = me[1], y = me[2], shape = 23, fill = '#FFD43B', color = 'black', size = 7, stroke = 1.2) +
      scale_color_manual(values = cat_colors) +
      labs(x = paste0('PC1 score (', pc_names[1], ')'), y = paste0('PC2 score (', pc_names[2], ')'), color = NULL) +
      pca_theme + theme(legend.position = 'top', axis.title = element_text(size = 12))
  }) |> bindCache(design_key())

  # 지도에서 점 클릭 → 그 신발 정보 + "여기서 시작"
  clicked_id <- reactiveVal(NULL)
  observeEvent(input$pca_map_click, {
    hit <- nearPoints(map_df, input$pca_map_click, xvar = 'PC1', yvar = 'PC2', maxpoints = 1, threshold = 10)
    if (nrow(hit) > 0) clicked_id(hit$id)
  })
  output$pca_clicked_ui <- renderUI({
    req(clicked_id())
    id <- clicked_id()
    div(style = 'display:grid; grid-template-columns: 70px 1fr; gap: 8px; align-items: center;',
        plotOutput('pca_clicked_plot', height = '70px'),
        div(strong(paste0('#', id, ' ', shoes_meta$category[id], ', d = ', round(distances()[id], 2))), br(),
            actionButton('pca_start_clicked', 'Start from this shoe', class = 'btn-sm')))
  })
  output$pca_clicked_plot <- renderPlot({
    req(clicked_id()); par(mar = rep(0, 4)); show_shoe(read_catalogue_shoe(clicked_id()))
  })
  observeEvent(input$pca_start_clicked, {
    updateNumericInput(session, 'pca_id', value = clicked_id())
    start_catalogue(clicked_id())
  })

  output$pca_dist_say <- renderText({
    m <- matches()
    paste0('Closest shoe: #', m$id[1], ' (', m$category[1], '), d = ', round(m$distance[1], 2), '. ',
           'The map shows only PC1 and PC2, but d uses all K = ', K(), ' scores, ',
           'so the closest-looking dot is not always the best match. Click any dot to start from that shoe.')
  })

  # 단계 1: (신발 - 평균) 예시 → 가장 많이 퍼지는 방향 → v1, v2, v3
  output$pca_eigen_plot <- renderPlot({
    examples <- sapply(c('Boots', 'Sandals', 'Shoes'), function(ct) which(shoes_meta$category == ct)[1])
    layout(matrix(1:8, nrow = 1), widths = c(3, 3, 3, 1.2, 2.4, 3, 3, 3))
    par(mar = c(0.5, 0.4, 3, 0.4))
    for (id in examples) show_signed(read_catalogue_shoe(id) - shoe_pca$center, paste0('#', id, ' - avg'), cex = 1)
    show_symbol('...', cex = 1.6)
    show_symbol('largest\nspread\n->', cex = 1.1)
    for (j in 1:3) show_signed(shoe_pca$rotation[, j], paste0('v', j, '  (', round(explained_var[j] * 100, 1), '%)'), cex = 1)
  }) |> bindCache('eigen')

  # 단계 2: (디자인 - 평균) x v1 = 픽셀별 곱 → 다 더하면 점수 1
  output$pca_inner_plot <- renderPlot({
    difference <- design_pixels() - shoe_pca$center
    product    <- difference * shoe_pca$rotation[, 1]
    layout(matrix(1:5, nrow = 1), widths = c(3, 0.7, 3, 0.7, 3))
    par(mar = c(0.5, 0.3, 3.5, 0.3))
    show_signed(difference, 'your design - avg', cex = 1)
    show_symbol('x', cex = 1.4)
    show_signed(shoe_pca$rotation[, 1], 'v1', cex = 1)
    show_symbol('=', cex = 1.4)
    show_signed(product, paste0('add up = ', round(sum(product), 1), '\n= PC1 slider ', round(sum(product) / shoe_pca$sdev[1], 1), ' SD'), cex = 1)
  }) |> bindCache(design_key())

  # 단계 3: 평균 + 점수 x 고유신발 + ... = 디자인
  output$pca_decomp_plot <- renderPlot({
    s <- design_K()
    n_show <- min(3, length(s))
    layout(matrix(1:(2 * n_show + 3), nrow = 1), widths = c(3, rep(c(0.7, 3), n_show), 1.1, 3))
    par(mar = c(0.5, 0.3, 3, 0.3))
    show_shoe(shoe_pca$center, 'avg', cex = 1)
    for (j in 1:n_show) {
      show_symbol('+', cex = 1.4)
      show_signed(s[j] * shoe_pca$rotation[, j], paste0(round(s[j], 1), ' v', j), cex = 1)
    }
    show_symbol(if (length(s) > n_show) '+...=' else '=', cex = 1.2)
    show_shoe(design_pixels(), 'design', highlight = TRUE, cex = 1)
  }) |> bindCache(design_key())

  # 단계 4: 디자인 vs best match (둘 다 K로 복원) → PC별 (차이)^2 → 더하고 루트 = d
  output$pca_dist_plot <- renderPlot({
    s    <- design_K()
    k    <- length(s)
    best <- matches()$id[1]
    b    <- shoe_pca$x[best, 1:k]
    sq   <- unname((s - b)^2)
    layout(matrix(1:6, nrow = 1), widths = c(3, 0.9, 3, 0.9, 6, 3))
    par(mar = c(0.5, 0.4, 3, 0.4))
    show_shoe(design_pixels(), paste0('your design\n(K = ', k, ')'), highlight = TRUE, cex = 1)
    show_symbol('vs', cex = 1.4)
    show_shoe(rebuild_shoe(b), paste0('best match #', best, '\n(rebuilt, K = ', k, ')'), cex = 1)
    show_symbol('->', cex = 1.4)
    par(mar = c(3.5, 3, 3, 0.5))
    bp <- barplot(sq, col = main_color, border = NA, space = 0.35, las = 1, cex.axis = 0.8,
                  main = bquote((difference)^2 ~ 'on each PC'), cex.main = 1)
    show_at <- unique(c(1:min(5, k), k))                             # x축: 1~5와 마지막 PC만
    axis(1, at = bp[show_at], labels = show_at, tick = FALSE, cex.axis = 0.75, line = -0.8, gap.axis = 0)
    if (k > 6) axis(1, at = mean(bp[c(6, k - 1)]), labels = '...', tick = FALSE, cex.axis = 0.9, line = -0.8)
    mtext('PC', side = 1, line = 1.6, cex = 0.75, col = 'grey40')
    par(mar = c(0.5, 0.4, 3, 0.4))
    total <- round(sum(sq), 1)
    plot.new()
    text(0.5, 0.72, paste0('add up = ', total), cex = 1.25, col = 'grey20')
    text(0.5, 0.38, bquote(d == sqrt(.(total)) ~ '=' ~ .(round(sqrt(sum(sq)), 2))), cex = 1.45, col = main_color, font = 2)
  }) |> bindCache(design_key())

  # -------------------------------------------------------------------
  # 3-6. 패널 B: What each PC means
  # -------------------------------------------------------------------
  output$pca_morph_plot <- renderPlot({
    j <- as.integer(input$pca_pc)
    par(mfrow = c(1, 5), mar = c(0.5, 0.5, 2.5, 0.5))
    for (c in -2:2) show_shoe(pc_shoe(j, c), if (c == 0) 'Average' else paste0(ifelse(c > 0, '+', ''), c, ' SD'), cex = 1)
  }) |> bindCache(input$pca_pc)

  output$pca_pc_box <- renderPlot({
    j <- as.integer(input$pca_pc)
    ggplot(data.frame(score = shoe_pca$x[, j], Category = shoes_meta$category), aes(x = score, y = Category, fill = Category)) +
      geom_boxplot(alpha = 0.8, show.legend = FALSE, outlier.size = 0.5) +
      scale_fill_manual(values = cat_colors) +
      scale_x_continuous(breaks = seq(-15, 15, by = 5)) +
      coord_cartesian(xlim = c(-15, 15)) +            # 모든 PC에서 같은 축 → 상자 너비를 바로 비교
      labs(x = paste0('PC', j, ' score'), y = NULL) +
      pca_theme
  }) |> bindCache(input$pca_pc)

  output$pca_pc_say <- renderText({
    j <- as.integer(input$pca_pc)
    medians <- tapply(shoe_pca$x[, j], shoes_meta$category, median)
    paste0('PC', j, ' (', round(explained_var[j] * 100, 1), '%): ', pc_names[j], '. ',
           names(which.min(medians)), ' score lowest, ', names(which.max(medians)), ' highest. ',
           'Your design: ', round(design_full()[j], 1), '. Boots stand apart on PC1-PC2; the other three overlap.')
  })

  # -------------------------------------------------------------------
  # 3-7. 패널 C: Choosing K
  # -------------------------------------------------------------------
  test_correct <- reactive({
    if (is.null(selfcheck)) return(NULL)
    sum(sapply(selfcheck$pixels, function(px) find_matches(get_score(px, K()), n = 1)$category) == selfcheck$category)
  })

  output$pca_k_cards <- renderUI({
    k <- K()
    cards <- list(
      metric_card(paste0('Variance kept (K = ', k, ')'), paste0(round(cumulative_var[k] * 100, 1), '%')),
      metric_card('Best match same category', rate_text(k)),
      metric_card('Numbers per shoe', paste0(k, ' vs 4,096')))
    if (!is.null(selfcheck)) cards <- c(cards, list(metric_card('Test photos correct', paste0(test_correct(), ' of ', nrow(selfcheck)))))
    div(class = if (is.null(selfcheck)) 'pca-grid3' else 'pca-grid4', cards)
  })

  # 그래프에서 클릭한 점의 K (일치율 그래프는 실제로 계산한 K로 맞춤)
  clicked_K <- reactiveVal(0)    # 0 = 아직 클릭 안 함
  lapply(1:3, function(i) {
    observeEvent(input[[paste0('pca_kclick_', i)]], {
      x <- input[[paste0('pca_kclick_', i)]]$x
      clicked_K(if (i == 3) results$K_grid[which.min(abs(results$K_grid - x))] else min(max(round(x), 1), K_max))
    })
  })

  # K 그래프 세 개 공통 장식: 현재 K(점선 + 보라 라벨), 클릭한 K(검은 라벨), 제목
  #   value_at(k) = 그 K에서의 값(%),  label_at(k) = 현재 K 라벨 글자
  k_decorate <- function(p, value_at, label_at, title, subtitle = NULL) {
    k <- K(); ck <- clicked_K()
    p <- p + geom_vline(xintercept = k, linetype = 'dashed') +
      annotate('label', x = k, y = value_at(k), label = label_at(k), hjust = if (k > K_max * 0.6) 1.1 else -0.1,
               size = 4, fill = 'white', color = main_color, fontface = 'bold')
    if (ck > 0) {
      p <- p + annotate('point', x = ck, y = value_at(ck), size = 4, shape = 21, fill = 'white', color = 'black', stroke = 1.5) +
        annotate('label', x = ck, y = value_at(ck), label = paste0('K = ', ck, ': ', round(value_at(ck), 1), '%'),
                 vjust = -0.6, hjust = if (ck > K_max * 0.6) 1 else 0, size = 3.9,
                 fill = '#222222', color = 'white', fontface = 'bold', label.size = 0)
    }
    p + labs(title = title, subtitle = subtitle, x = 'K', y = '%') + pca_theme
  }

  output$pca_cumvar_plot <- renderPlot({
    kept <- function(k) cumulative_var[k] * 100
    p <- ggplot(data.frame(K = 1:K_max, v = kept(1:K_max)), aes(K, v)) +
      geom_hline(yintercept = c(80, 90), linetype = 'dotted', color = 'grey50') +
      geom_line(color = main_color, linewidth = 1)
    k_decorate(p, kept, function(k) paste0(round(kept(k), 1), '%'), 'Variance kept')
  }) |> bindCache(K(), clicked_K())

  output$pca_error_plot <- renderPlot({
    left_out <- function(k) (1 - cumulative_var[k]) * 100
    p <- ggplot() +
      geom_line(data = data.frame(K = 1:K_max, v = left_out(1:K_max)), aes(K, v), color = 'grey60', linewidth = 1) +
      geom_point(data = data.frame(K = results$K_grid, v = results$rebuild_err * 100), aes(K, v), color = main_color, size = 2.2)
    k_decorate(p, left_out, function(k) paste0(round(left_out(k), 1), '%'),
               'Rebuild error', 'dots: measured, line: 100% - variance kept')
  }) |> bindCache(K(), clicked_K())

  output$pca_rate_plot <- renderPlot({
    rate <- function(k) match_rate_at(k) * 100
    p <- ggplot(data.frame(K = results$K_grid, v = results$match_rate * 100), aes(K, v)) +
      geom_hline(yintercept = results$pixel_rate * 100, linetype = 'dotted') +
      annotate('text', x = K_max, y = results$pixel_rate * 100, label = 'all pixels', hjust = 1, vjust = 1.5, size = 3.8) +
      geom_line(color = main_color, linewidth = 1) +
      geom_point(color = main_color, size = 2)
    k_decorate(p, rate, rate_text, 'Best match same category')
  }) |> bindCache(K(), clicked_K())

  output$pca_k_say <- renderText({
    paste0('Rebuild error = variance left out, so the dots sit on the line. The match rate stops rising at about K = ',
           rec_K, ' (', round(match_rate_at(rec_K) * 100), '%), close to using all 4,096 pixels (',
           round(results$pixel_rate * 100), '%). More PCs mostly add noise.')
  })

  output$pca_strip_plot <- renderPlot({
    lab <- data.frame(direction = names(strip_var), label = paste0('var ', round(strip_var, 1)))
    ggplot(strip_df, aes(x = value, y = direction)) +
      geom_point(position = position_jitter(height = 0.22, width = 0, seed = 1), color = main_color, alpha = 0.2, size = 0.9) +
      geom_text(data = lab, aes(x = max(strip_df$value), y = direction, label = label), hjust = 1, vjust = -1.8, size = 3.8) +
      labs(x = 'Score', y = NULL) + pca_theme
  }) |> bindCache('strip')

  # 같은 디자인을 K = 3, 10, 추천 K, 300으로 검색
  output$pca_kmatch_plot <- renderPlot({
    s  <- design_full()
    Ks <- sort(unique(c(3, 10, rec_K, K_max)))
    par(mfrow = c(2, length(Ks)), mar = c(0.5, 0.5, 3, 0.5))
    for (k in Ks) show_shoe(rebuild_shoe(s[1:k]), paste0('K = ', k), cex = 1)
    for (k in Ks) {
      m <- find_matches(s[1:k], exclude = start()$id, n = 1)
      show_shoe(read_catalogue_shoe(m$id), paste0('#', m$id, ' ', m$category), highlight = TRUE, cex = 0.95)
    }
  }) |> bindCache(start()$key, slider_sd())

  # -------------------------------------------------------------------
  # 3-8. 패널 D: Where PCA struggles
  # -------------------------------------------------------------------
  output$pca_robust_plot <- renderPlot({
    type    <- input$pca_transform
    photo   <- if (!is.null(start()$pixels)) start()$pixels else design_pixels()
    changed <- transform_shoe(photo, type)
    before  <- find_matches(get_score(photo,   K()), exclude = start()$id, n = 1)
    after   <- find_matches(get_score(changed, K()), exclude = start()$id, n = 1)
    par(mfrow = c(1, 4), mar = c(0.5, 0.5, 4, 0.5))
    show_shoe(photo, 'Photo', cex = 1)
    show_shoe(read_catalogue_shoe(before$id), paste0('Best match\n#', before$id, ' ', before$category), cex = 1)
    show_shoe(changed, transform_labels[[type]], cex = 1)
    show_shoe(read_catalogue_shoe(after$id), paste0('Best match now\n#', after$id, ' ', after$category), cex = 1)
  }) |> bindCache(design_key(), input$pca_transform)

  output$pca_robust_cards <- renderUI({
    type <- input$pca_transform
    div(class = 'pca-grid2', style = 'margin-top: 8px;',
        metric_card('All 2,000 shoes, original', paste0(round(results$robust[['original']] * 100), '% same category')),
        metric_card(paste0('All 2,000 shoes, ', tolower(transform_labels[[type]])),
                    paste0(round(results$robust[[type]] * 100), '% same category')))
  })

  output$pca_robust_say <- renderText(
    'PCA compares pixel positions, not shapes, so a small change to a photo can change the best match. Photos work best when taken like the catalogue: white background, side view, toe pointing left.'
  )

  # -------------------------------------------------------------------
  # 3-9. Takeaways
  # -------------------------------------------------------------------
  output$pca_takeaways <- renderUI({
    worst <- names(which.min(results$robust[c('flip', 'shift', 'dark')]))
    tags$ol(
      tags$li('A shoe is just a set of scores, so you can design a shoe by setting scores and search with it.'),
      tags$li(paste0(rec_K, ' scores per shoe keep ', round(cumulative_var[rec_K] * 100), '% of the variance and match ',
                     round(match_rate_at(rec_K) * 100), '% of the time (all pixels: ', round(results$pixel_rate * 100), '%).')),
      tags$li(paste0('PC1 has the largest variance (', round(explained_var[1] * 100, 1),
                     '%), but each PC mixes features that change together.')),
      tags$li(paste0('PCA compares pixel positions: "', transform_labels[[worst]], '" drops the match rate to ',
                     round(results$robust[[worst]] * 100), '%.'))
    )
  })
}
