# =====================================================================
# pca_tab.R  —  Project 3 PCA 탭 (한 페이지)
#
#   1 Choose a shoe            : 신발 고르기 + K
#   2 Your most similar shoes  : 결과 + 예측 (P2 Shoe Search)
#   3 Eigenshoes               : 고유신발이란? 어떻게 구하나
#   4 From photo to scores     : 점수 = 내적
#   5 Finding the best match   : 거리
#   6 What each PC means       : PC 해석 + 신발 디자인 슬라이더
#   7 Why PC1 comes first      : 최대 분산 방향
#   8 How many PCs?            : K 선택 근거
#   9 Why K changes the match
#   10 Where PCA struggles     : 한계
#   Takeaways
#
#   필요한 파일: shoes_meta.csv, shoe_pca_model.rds, shoe_images.rds, pca_results.rds
#                selfcheck/ (교수님 테스트 사진, 없으면 자동으로 빠짐)
# =====================================================================
library(shiny)
library(bslib)
library(ggplot2)
library(png)
library(jpeg)


# ---------------------------------------------------------------------
# 0. 앱이 켜질 때 한 번만 읽기
# ---------------------------------------------------------------------
shoe_pca    <- readRDS('shoe_pca_model.rds')
results     <- readRDS('pca_results.rds')
shoe_images <- readRDS('shoe_images.rds')    # 행 하나 = 신발 하나 (0~255)
shoes_meta  <- read.csv('shoes_meta.csv')

n_shoes  <- nrow(shoe_pca$x)          # 2000
K_max    <- ncol(shoe_pca$x)          # 300
n_pixels <- length(shoe_pca$center)   # 4096
rec_K    <- results$rec_K             # 추천 K

explained_var  <- shoe_pca$sdev^2 / sum(shoe_pca$sdev^2)
cumulative_var <- cumsum(explained_var)

# cum_sq[i, K] = 신발 i의 처음 K개 점수 제곱합 (거리 계산용)
cum_sq <- t(apply(shoe_pca$x^2, 1, cumsum))

cat_colors <- c('Boots' = '#D55E00', 'Sandals' = '#E69F00',
                'Shoes' = '#0072B2', 'Slippers' = '#CC79A7')
main_color <- '#5B3A9E'

pca_theme <- theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = 'bold', size = 16),
        plot.subtitle = element_text(color = 'grey40', size = 12),
        panel.grid.minor = element_blank())

transform_labels <- c(flip = 'Flip left-right', shift = 'Shift 5 px right', dark = 'Make darker')

# PC1~PC3 이름: -2SD ~ +2SD 그림을 보고 우리가 붙인 해석
pc_names <- c('tall and light  <->  low and dark',
              'low and flat  <->  tall with a dark top',
              'dark ankle shoe  <->  light sneaker')

map_df <- data.frame(id = seq_len(n_shoes), PC1 = shoe_pca$x[, 1], PC2 = shoe_pca$x[, 2],
                     Category = shoes_meta$category)


# ---------------------------------------------------------------------
# 1. 도우미 함수
# ---------------------------------------------------------------------

# 점수: score_j = (사진 - 평균) · 고유신발_j
get_score <- function(pixels, K) {
  as.vector(crossprod(shoe_pca$rotation[, 1:K, drop = FALSE], pixels - shoe_pca$center))
}

# 복원: 평균 + sum(점수_j x 고유신발_j)
rebuild_shoe <- function(scores) {
  K <- length(scores)
  shoe_pca$center + as.vector(shoe_pca$rotation[, 1:K, drop = FALSE] %*% scores)
}

# 모든 신발까지의 거리. (a - b)^2 = a^2 - 2ab + b^2 로 풀어서 빠르게 계산
all_distances <- function(scores, exclude = NULL) {
  K  <- length(scores)
  d2 <- cum_sq[, K] - 2 * as.vector(shoe_pca$x[, 1:K, drop = FALSE] %*% scores) + sum(scores^2)
  d  <- sqrt(pmax(d2, 0))
  if (!is.null(exclude)) d[exclude] <- Inf    # 자기 자신 제외
  d
}

find_matches <- function(scores, exclude = NULL, n = 5) {
  d <- all_distances(scores, exclude)
  top <- order(d)[1:n]
  data.frame(id = top, category = shoes_meta$category[top], distance = d[top])
}

match_rate_at <- function(K) approx(results$K_grid, results$match_rate, xout = K, rule = 2)$y

read_catalogue_shoe <- function(id) as.integer(shoe_images[id, ]) / 255

transform_shoe <- function(pixels, type) {
  m <- matrix(pixels, 64, 64)
  m <- switch(type, flip = m[, 64:1], shift = cbind(matrix(1, 64, 5), m[, 1:59]), dark = m * 0.8)
  as.vector(m)
}

show_shoe <- function(pixels, title = '', highlight = FALSE) {
  plot(as.raster(matrix(pmin(pmax(pixels, 0), 1), 64, 64)))
  if (highlight) rect(0, 0, 64, 64, border = main_color, lwd = 4)
  title(main = title, cex.main = 1.3, font.main = 2, col.main = '#222222')
}

# +/- 값 그림: 회색 = 0, 흰색 = +, 검은색 = -
show_signed <- function(values, title = '') show_shoe(0.5 + values / (2 * max(abs(values))), title)

show_symbol <- function(symbol, cex = 2.2) {
  plot.new()
  text(0.5, 0.5, symbol, cex = cex, col = 'grey30')
}

# 업로드 사진 → 64x64 흑백
photo_to_pixels <- function(path, name = path) {
  ext <- tolower(tools::file_ext(name))
  img <- if (ext == 'png') readPNG(path) else readJPEG(path)
  if (length(dim(img)) == 3) {
    n_ch <- dim(img)[3]
    gray <- if (n_ch >= 3) 0.299 * img[, , 1] + 0.587 * img[, , 2] + 0.114 * img[, , 3] else img[, , 1]
    if (n_ch %in% c(2, 4)) gray <- gray * img[, , n_ch] + (1 - img[, , n_ch])   # 투명 → 흰색
    img <- gray
  }
  h <- nrow(img); w <- ncol(img); s <- max(h, w)
  square <- matrix(1, s, s)                                   # 흰 여백으로 정사각형
  square[(s - h) %/% 2 + 1:h, (s - w) %/% 2 + 1:w] <- img
  if (s < 64) {
    idx <- ceiling(seq_len(64) * s / 64)
    return(as.vector(square[idx, idx]))
  }
  A <- outer(1:64, ceiling(seq_len(s) * 64 / s), '==') * 1   # 64칸으로 평균
  A <- A / rowSums(A)
  as.vector(A %*% square %*% t(A))
}

metric_card <- function(label, value) {
  div(class = 'pca-metric', div(class = 'pca-metric-label', label), div(class = 'pca-metric-value', value))
}


# ---------------------------------------------------------------------
# 2. 시작할 때 한 번만 계산
# ---------------------------------------------------------------------
selfcheck <- NULL
if (file.exists('selfcheck/labels.csv')) {
  selfcheck <- read.csv('selfcheck/labels.csv')
  selfcheck$pixels <- lapply(file.path('selfcheck', selfcheck$photo), photo_to_pixels)
}

# 섹션 7: PC1, PC2, PC3 방향의 점수
direction_names <- c('PC3', 'PC2', 'PC1')
strip_df <- data.frame(direction = factor(rep(direction_names, each = n_shoes), levels = direction_names),
                       value = c(shoe_pca$x[, 3], shoe_pca$x[, 2], shoe_pca$x[, 1]))
strip_var <- tapply(strip_df$value, strip_df$direction, var)



# ---------------------------------------------------------------------
# 3. UI
# ---------------------------------------------------------------------
pca_css <- "
.pca-page { max-width: 1150px; margin: 0 auto; padding: 12px 0 48px; font-size: 16px; line-height: 1.6; color: #222; }
.pca-sec { border: 1px solid #e4e6ea; border-radius: 14px; padding: 22px 26px; margin-bottom: 18px; background: #fff; }
.pca-sec h4 { font-size: 1.35rem; font-weight: 700; margin-bottom: 4px; display: flex; align-items: center; }
.pca-sec h5 { font-size: 1rem; font-weight: 700; margin-top: 6px; }
.pca-hero { background: #F6F3FC; border-color: #E4DAF4; }
.pca-hero h2 { font-size: 2rem; font-weight: 800; margin-bottom: 4px; }
.pca-num { display: inline-flex; flex: none; width: 30px; height: 30px; border-radius: 50%; background: #5B3A9E; color: #fff;
           font-size: 15px; font-weight: 700; align-items: center; justify-content: center; margin-right: 10px; }
.pca-sub { color: #555; font-size: 15px; margin-bottom: 10px; }
.pca-say { background: #F4F0FB; color: #3A2470; border-left: 4px solid #5B3A9E; padding: 10px 14px; margin-top: 12px; font-size: 15px; }
.pca-note { margin-top: 12px; padding: 10px 14px; background: #FFF8E6; border: 1px solid #F3E2B3; border-radius: 10px; color: #5C4813; font-size: 14.5px; }
.pca-formula { background: #FAFAFA; border: 1px solid #eee; border-radius: 10px; padding: 2px 14px 8px; margin: 6px 0 10px; }
.pca-formula .pca-sub { text-align: center; margin: -6px 0 0; font-size: 14px; }
.pca-options { display: grid; gap: 10px; align-items: stretch; }
.pca-options-3 { grid-template-columns: 1fr auto 1fr auto 1fr; }
.pca-options-4 { grid-template-columns: 1fr auto 1fr auto 1fr auto 1fr; }
.pca-option { border: 1px solid #E4DAF4; border-radius: 10px; padding: 12px 14px; background: #FBFAFE;
              display: flex; flex-direction: column; justify-content: space-between; }
.pca-option .form-group, .pca-option .shiny-input-container { margin-bottom: 0; }
.pca-option .shiny-file-input-progress { display: none; }
.pca-option-title { font-weight: 700; margin-bottom: 8px; }
.pca-or { align-self: center; color: #888; font-weight: 700; }
.pca-test-btns { display: flex; gap: 6px; }
.pca-test-btns .btn { flex: 1; }
.pca-now { margin-top: 12px; padding: 8px 14px; background: #F5F6F8; border-radius: 8px; font-weight: 600; }
.pca-krow { display: grid; grid-template-columns: 1fr 150px; gap: 24px; align-items: end; margin-top: 14px; }
.pca-badges { display: flex; gap: 10px; flex-wrap: wrap; margin-top: 6px; }
.pca-badge { padding: 5px 14px; border-radius: 999px; font-weight: 700; font-size: 15px; background: #F5F6F8; }
.pca-badge-ok { background: #E3F4E8; color: #1E6B35; }
.pca-badge-no { background: #FBE6E6; color: #9B2C2C; }
.pca-grid2 { display: grid; grid-template-columns: 1fr 1fr; gap: 20px; align-items: start; }
.pca-grid3 { display: grid; grid-template-columns: repeat(3, 1fr); gap: 14px; }
.pca-grid4 { display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px; }
.pca-metric { background: #F5F6F8; border-radius: 10px; padding: 10px 14px; }
.pca-metric-label { font-size: 14px; color: #555; }
.pca-metric-value { font-size: 24px; font-weight: 800; color: #5B3A9E; }
.pca-design { display: grid; grid-template-columns: 1fr 1.6fr; gap: 24px; align-items: start; }
.pca-design-label { font-weight: 700; font-size: 14px; margin-top: 6px; }
.pca-design-ctrl { display: grid; grid-template-columns: 64px 1fr 64px; gap: 10px; align-items: center; }
.pca-design-ctrl .form-group, .pca-design-ctrl .shiny-input-container { margin-bottom: 0; }
.pca-design-ctrl .irs-min, .pca-design-ctrl .irs-max { display: none; }
.pca-design-btns { display: flex; gap: 8px; margin-top: 8px; }
.pca-pills .shiny-options-group { display: flex; gap: 8px; flex-wrap: wrap; }
.pca-pills label.radio-inline { padding: 0; margin: 0; }
.pca-pills input[type=radio] { position: absolute; opacity: 0; }
.pca-pills input[type=radio] + span { display: inline-block; padding: 6px 16px; border: 1px solid #c9cfd8; border-radius: 999px; cursor: pointer; font-weight: 600; }
.pca-pills input[type=radio]:checked + span { background: #5B3A9E; color: #fff; border-color: #5B3A9E; }
.pca-page ol li { margin-bottom: 6px; }
"

pca_section <- function(num, title, subtitle = NULL, ...) {
  div(class = 'pca-sec',
      h4(if (!is.null(num)) span(class = 'pca-num', num), title),
      if (!is.null(subtitle)) p(class = 'pca-sub', subtitle),
      ...)
}
pca_say <- function(id) div(class = 'pca-say', textOutput(id, inline = TRUE))

# 수식 + 짧은 기호 설명
pca_formula <- function(tex, note = NULL) {
  div(class = 'pca-formula', p(tex), if (!is.null(note)) p(class = 'pca-sub', note))
}

option_card <- function(title, ...) div(class = 'pca-option', div(class = 'pca-option-title', title), ...)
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
                    lapply(seq_len(nrow(selfcheck)), function(i) actionButton(paste0('pca_test_', i), as.character(i)))))
  ))
}


pca_ui <- nav_panel(
  'PCA',
  withMathJax(),
  div(
    class = 'pca-page',
    tags$style(HTML(pca_css)),

    div(class = 'pca-sec pca-hero',
        h2('Shoe finder'),
        p('Pick or upload a shoe, and we find the most similar shoes among 2,000. ',
          'PCA turns each photo (4,096 pixels) into a few scores, and we compare the scores. ',
          'Scroll down to see how it works.')),

    # ---- 1 ----
    pca_section(
      1, 'Choose a shoe', 'Pick one option. The whole page updates.',
      div(class = paste('pca-options', if (is.null(selfcheck)) 'pca-options-3' else 'pca-options-4'), choose_cards),
      uiOutput('pca_now'),
      div(class = 'pca-krow',
          sliderInput('pca_k', 'Number of PCs (K)', min = 1, max = K_max, value = rec_K, step = 1, width = '100%'),
          numericInput('pca_k_num', 'or type K', value = rec_K, min = 1, max = K_max, width = '100%')),
      p(class = 'pca-sub', paste0('K = number of scores per shoe. K = ', rec_K, ' works best (section 8).'))
    ),

    # ---- 2 ----
    pca_section(
      2, 'Your most similar shoes', 'd = distance between scores. Smaller d = more similar.',
      plotOutput('pca_matches_plot', height = '230px'),
      uiOutput('pca_badges'),
      uiOutput('pca_photo_check')
    ),

    # ---- 3 ----
    pca_section(
      3, 'Eigenshoes',
      'An eigenshoe is one typical way shoes differ from the average shoe. White = brighter, black = darker, gray = no change.',
      plotOutput('pca_eigen_plot', height = '190px'),
      div(class = 'pca-grid3',
          pca_formula('$$\\mathbf{x}_i - \\bar{\\mathbf{x}}$$', '1. each shoe minus the average shoe (P2 Step 2)'),
          pca_formula('$$S = \\tfrac{1}{n-1} \\sum_i (\\mathbf{x}_i - \\bar{\\mathbf{x}})(\\mathbf{x}_i - \\bar{\\mathbf{x}})^\\top$$',
                      '2. which pixels get brighter or darker together'),
          pca_formula('$$S\\,\\mathbf{v}_j = \\lambda_j \\mathbf{v}_j$$',
                      '3. v_1, v_2, v_3 = the three pictures above; lambda = the % on each')),
      pca_say('pca_eigen_say')
    ),

    # ---- 4 ----
    pca_section(
      4, 'From photo to scores', NULL,
      pca_formula('$$\\text{score}_j = (\\mathbf{x} - \\bar{\\mathbf{x}}) \\cdot \\mathbf{v}_j$$',
                  'the pictures below: (your shoe - average) x eigenshoe 1, pixel by pixel, then add up = score 1'),
      plotOutput('pca_inner_plot', height = '200px'),
      pca_formula('$$\\hat{\\mathbf{x}} = \\bar{\\mathbf{x}} + \\textstyle\\sum_{j=1}^{K} \\text{score}_j \\, \\mathbf{v}_j$$',
                  'the pictures below: average + each score x its eigenshoe = rebuilt shoe, compare it with yours'),
      plotOutput('pca_decomp_plot', height = '200px'),
      pca_say('pca_decomp_say')
    ),

    # ---- 5 ----
    pca_section(
      5, 'Finding the best match', NULL,
      pca_formula('$$d = \\sqrt{\\textstyle\\sum_{j=1}^{K} \\left(\\text{score}_j^{\\,\\text{you}} - \\text{score}_j^{\\,\\text{shoe}}\\right)^2}$$',
                  'in the bar chart: the gap between the black bar and another bar on each PC is one (score difference). Small gaps on every PC = small d = best match'),
      div(class = 'pca-grid2',
          div(h5('Scores on the first 10 PCs'), plotOutput('pca_dist_bars', height = '300px')),
          div(h5('PC1 and PC2 only (click a dot)'),
              plotOutput('pca_map', height = '300px', click = 'pca_map_click'),
              uiOutput('pca_clicked_ui'))),
      pca_say('pca_dist_say')
    ),

    # ---- 6 ----
    pca_section(
      6, 'What does each PC mean?',
      'Start from the average shoe and move along one PC, from -2 to +2 standard deviations.',
      div(class = 'pca-pills',
          radioButtons('pca_pc', NULL, inline = TRUE,
                       choiceNames = paste0('PC', 1:3, ' (', round(explained_var[1:3] * 100, 1), '%)'),
                       choiceValues = 1:3)),
      plotOutput('pca_morph_plot', height = '190px'),
      div(class = 'pca-grid2',
          plotOutput('pca_pc_box', height = '230px'),
          pca_say('pca_pc_say')),
      div(class = 'pca-note',
          strong('A PC is not one clean feature. '),
          'PCA looks for the largest pixel variance, not for height or width. ',
          'Features that change together end up in one PC: PC1 changes height and brightness at the same time. ',
          'The PC names are our reading of the pictures.')
    ),

    # ---- 7 ----
    pca_section(
      7, 'Why PC1 comes first',
      'Each dot is a shoe, placed by its score on that PC.',
      plotOutput('pca_strip_plot', height = '260px'),
      pca_say('pca_strip_say')
    ),

    # ---- 8 ----
    pca_section(
      8, 'How many PCs do we need?', NULL,
      uiOutput('pca_k_cards'),
      br(),
      div(class = 'pca-grid3',
          plotOutput('pca_cumvar_plot', height = '260px'),
          plotOutput('pca_error_plot',  height = '260px'),
          plotOutput('pca_rate_plot',   height = '260px')),
      pca_say('pca_k_say')
    ),

    # ---- 9 ----
    pca_section(
      9, 'Why K changes the best match',
      'Top: your shoe rebuilt with K PCs. Bottom: the best match for that K, rebuilt the same way.',
      plotOutput('pca_kmatch_plot', height = '400px'),
      pca_say('pca_kmatch_say')
    ),

    # ---- 10 ----
    pca_section(
      10, 'Where PCA struggles', 'Change the photo slightly and search again.',
      div(class = 'pca-pills',
          radioButtons('pca_transform', NULL, inline = TRUE,
                       choiceNames = unname(transform_labels), choiceValues = names(transform_labels))),
      plotOutput('pca_robust_plot', height = '230px'),
      uiOutput('pca_robust_cards'),
      pca_say('pca_robust_say')
    ),

    # ---- 11 ----
    pca_section(
      11, 'Design your own shoe',
      'Start from the average shoe and move the sliders. The small pictures show each PC at -2 SD and +2 SD.',
      div(class = 'pca-design',
          div(lapply(1:3, function(j) {
                div(div(class = 'pca-design-label',
                        paste0('PC', j, ': ', pc_names[j], ' (', round(explained_var[j] * 100, 1), '%)')),
                    div(class = 'pca-design-ctrl',
                        plotOutput(paste0('pca_design_lo_', j), height = '64px', width = '64px'),
                        sliderInput(paste0('pca_design_', j), NULL, min = -3, max = 3, value = 0,
                                    step = 0.1, ticks = FALSE, width = '100%'),
                        plotOutput(paste0('pca_design_hi_', j), height = '64px', width = '64px')))
              }),
              div(class = 'pca-design-btns',
                  actionButton('pca_design_reset', 'Reset to average', class = 'btn-sm'),
                  actionButton('pca_design_mine', 'Start from my shoe', class = 'btn-sm'))),
          plotOutput('pca_design_plot', height = '200px')),
      pca_say('pca_design_say')
    ),

    pca_section(NULL, 'Takeaways', NULL, uiOutput('pca_takeaways'))
  )
)


# ---------------------------------------------------------------------
# 4. Server
# ---------------------------------------------------------------------
pca_server <- function(input, output, session) {

  # ================= 고른 신발 =================
  source_type <- reactiveVal('catalogue')
  test_id     <- reactiveVal(NULL)

  observeEvent(input$pca_upload, source_type('upload'))
  observeEvent(input$pca_id, source_type('catalogue'), ignoreInit = TRUE)
  observeEvent(input$pca_random, {
    updateNumericInput(session, 'pca_id', value = sample(n_shoes, 1))
    source_type('catalogue')
  })
  if (!is.null(selfcheck)) {
    lapply(seq_len(nrow(selfcheck)), function(i) {
      observeEvent(input[[paste0('pca_test_', i)]], { test_id(i); source_type('test') })
    })
  }

  # K: 슬라이더와 숫자 칸 연동
  observeEvent(input$pca_k, {
    if (!identical(as.integer(input$pca_k_num), as.integer(input$pca_k)))
      updateNumericInput(session, 'pca_k_num', value = input$pca_k)
  })
  observeEvent(input$pca_k_num, {
    v <- input$pca_k_num
    if (!is.na(v) && v >= 1 && v <= K_max && round(v) != input$pca_k)
      updateSliderInput(session, 'pca_k', value = round(v))
  })

  # 효율: 슬라이더를 끄는 동안 계속 다시 그리지 않도록, 멈추고 0.4초 뒤에 반영
  K <- debounce(reactive(as.integer(input$pca_k)), 400)

  catalogue_id <- reactive({
    if (source_type() != 'catalogue') return(NULL)
    id <- input$pca_id
    validate(need(!is.na(id) && id >= 1 && id <= n_shoes, paste0('Enter a number between 1 and ', n_shoes, '.')))
    as.integer(round(id))
  })

  selected_shoe <- reactive({
    switch(source_type(),
           upload = { req(input$pca_upload); photo_to_pixels(input$pca_upload$datapath, input$pca_upload$name) },
           test   = selfcheck$pixels[[test_id()]],
           read_catalogue_shoe(catalogue_id()))
  })

  # 효율: 그림 캐시용 "어떤 신발인지" 이름표
  shoe_key <- reactive({
    switch(source_type(),
           upload = paste0('u', input$pca_upload$datapath),
           test   = paste0('t', test_id()),
           paste0('c', catalogue_id()))
  })

  actual_category <- reactive({
    switch(source_type(),
           catalogue = shoes_meta$category[catalogue_id()],
           test      = selfcheck$category[test_id()],
           NULL)
  })

  output$pca_now <- renderUI({
    msg <- switch(source_type(),
      catalogue = paste0('Now showing: catalogue shoe #', catalogue_id(), ' (', actual_category(), ')'),
      upload    = paste0('Now showing: your photo (', input$pca_upload$name, ')'),
      test      = paste0('Now showing: test photo ', test_id(), ' (not in the catalogue, answer: ', actual_category(), ')'))
    div(class = 'pca-now', msg)
  })

  # 효율: 점수 300개와 거리는 한 번만 계산해서 여러 섹션이 같이 사용
  all_scores <- reactive(get_score(selected_shoe(), K_max))
  scores_K   <- reactive(all_scores()[1:K()])
  distances  <- reactive(all_distances(scores_K(), exclude = catalogue_id()))
  matches    <- reactive({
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
  }) |> bindCache(shoe_key(), K())

  output$pca_badges <- renderUI({
    predicted <- matches()$category[1]
    actual    <- actual_category()
    badges <- list(span(class = 'pca-badge', paste0('Predicted: ', predicted)))
    if (!is.null(actual)) {
      ok <- predicted == actual
      badges <- c(badges, list(span(class = 'pca-badge', paste0('Actual: ', actual)),
                               span(class = paste('pca-badge', if (ok) 'pca-badge-ok' else 'pca-badge-no'),
                                    if (ok) 'Correct' else 'Wrong')))
    }
    badges <- c(badges, list(span(class = 'pca-sub', style = 'align-self: center;',
                                  paste0('Prediction = category of the best match. Right ',
                                         round(match_rate_at(K()) * 100), '% of the time at K = ', K(), '.'))))
    div(class = 'pca-badges', badges)
  })

  output$pca_photo_check <- renderUI({
    if (source_type() != 'upload') return(NULL)
    my_error <- sum((selected_shoe() - rebuild_shoe(scores_K()))^2)
    pct <- round(mean((shoe_pca$total_sq - cum_sq[, K()]) < my_error) * 100)
    if (pct >= 95) {
      div(class = 'alert alert-warning mt-3',
          paste0('This photo is harder for PCA than ', pct, '% of catalogue shoes. ',
                 'Try a white background, a side view and the toe pointing left (section 10).'))
    } else {
      p(class = 'pca-sub mt-2', 'Photo check: OK. PCA describes this photo as well as a typical catalogue shoe.')
    }
  })


  # ================= 3. 고유신발 =================
  output$pca_eigen_plot <- renderPlot({
    par(mfrow = c(1, 3), mar = c(1, 1, 3.5, 1))
    for (j in 1:3) {
      show_signed(shoe_pca$rotation[, j],
                  paste0('Eigenshoe ', j, ': ', round(explained_var[j] * 100, 1), '% of variance'))
    }
  }) |> bindCache('eigen')

  output$pca_eigen_say <- renderText({
    paste0('Each eigenvector has 4,096 numbers. Folded into 64 x 64, it becomes an eigenshoe. ',
           'They are sorted by eigenvalue (variance), so eigenshoe 1 explains the most: ',
           round(explained_var[1] * 100, 1), '%. prcomp() does these steps for us.')
  })


  # ================= 4. 사진 → 점수 =================
  output$pca_inner_plot <- renderPlot({
    difference <- selected_shoe() - shoe_pca$center
    eigenshoe  <- shoe_pca$rotation[, 1]
    product    <- difference * eigenshoe
    layout(matrix(1:7, nrow = 1), widths = c(3, 0.8, 3, 0.8, 3, 1.2, 2.6))
    par(mar = c(1, 0.5, 3.5, 0.5))
    show_signed(difference, 'Your shoe - average')
    show_symbol('x')
    show_signed(eigenshoe, 'Eigenshoe 1')
    show_symbol('=')
    show_signed(product, 'Pixel by pixel')
    show_symbol('add\nup', cex = 1.5)
    show_symbol(paste0('score 1\n= ', round(sum(product), 1)), cex = 1.9)
  }) |> bindCache(shoe_key())

  output$pca_decomp_plot <- renderPlot({
    s <- scores_K()
    k <- length(s)
    n_show <- min(3, k)
    items <- list(list('img', shoe_pca$center, 'Average'))
    for (j in 1:n_show) {
      items <- c(items, list(list('sym', '+')),
                 list(list('signed', s[j] * shoe_pca$rotation[, j], paste0(round(s[j], 1), ' x eigenshoe ', j))))
    }
    items <- c(items, list(list('sym', if (k > n_show) '+ ... =' else '=')),
               list(list('img', rebuild_shoe(s), paste0('Rebuilt, K = ', k))),
               list(list('sym', 'vs')),
               list(list('img', selected_shoe(), 'Your shoe')))
    layout(matrix(seq_along(items), nrow = 1), widths = sapply(items, function(it) if (it[[1]] == 'sym') 1.3 else 3))
    par(mar = c(1, 0.5, 3, 0.5))
    for (it in items) {
      if (it[[1]] == 'img')    show_shoe(it[[2]], it[[3]])
      if (it[[1]] == 'signed') show_signed(it[[2]], it[[3]])
      if (it[[1]] == 'sym')    show_symbol(it[[2]])
    }
  }) |> bindCache(shoe_key(), K())

  output$pca_decomp_say <- renderText({
    s <- scores_K()
    kept <- sum(s^2) / sum((selected_shoe() - shoe_pca$center)^2)
    paste0('Your shoe as ', length(s), ' scores keeps ', round(kept * 100), '% of how it differs from the average.')
  })


  # ================= 5. 거리 =================
  output$pca_dist_bars <- renderPlot({
    s <- scores_K()
    n_show <- min(length(s), 10)
    d <- distances()
    best <- matches()$id[1]
    far  <- which.max(replace(d, is.infinite(d), -1))
    labels <- c('Your shoe', paste0('Best match (d = ', round(d[best], 1), ')'),
                paste0('Farthest shoe (d = ', round(d[far], 1), ')'))
    df <- data.frame(PC = factor(rep(paste0('PC', 1:n_show), 3), levels = paste0('PC', 1:n_show)),
                     score = c(s[1:n_show], shoe_pca$x[best, 1:n_show], shoe_pca$x[far, 1:n_show]),
                     shoe = factor(rep(labels, each = n_show), levels = labels))
    ggplot(df, aes(x = PC, y = score, fill = shoe)) +
      geom_hline(yintercept = 0, color = 'grey60') +
      geom_col(position = position_dodge(0.8), width = 0.75) +
      scale_fill_manual(values = setNames(c('#222222', main_color, '#C8C8C8'), labels)) +
      labs(x = NULL, y = 'Score', fill = NULL) +
      pca_theme + theme(legend.position = 'top', legend.direction = 'vertical')
  }) |> bindCache(shoe_key(), K())

  output$pca_map <- renderPlot({
    me  <- all_scores()[1:2]
    top <- map_df[matches()$id, ]
    top$from_x <- me[1]
    top$from_y <- me[2]
    ggplot(map_df, aes(x = PC1, y = PC2)) +
      geom_point(aes(color = Category), size = 1, alpha = 0.35) +
      geom_segment(data = top, aes(x = from_x, y = from_y, xend = PC1, yend = PC2), color = main_color, linewidth = 0.8) +
      geom_point(data = top, shape = 21, fill = main_color, color = 'white', size = 3.5) +
      annotate('point', x = me[1], y = me[2], shape = 23, fill = '#FFD43B', color = 'black', size = 6) +
      scale_color_manual(values = cat_colors) +
      labs(color = NULL) +
      pca_theme + theme(legend.position = 'top')
  }) |> bindCache(shoe_key(), K())

  clicked_id <- reactiveVal(NULL)
  observeEvent(input$pca_map_click, {
    hit <- nearPoints(map_df, input$pca_map_click, xvar = 'PC1', yvar = 'PC2', maxpoints = 1, threshold = 10)
    if (nrow(hit) > 0) clicked_id(hit$id)
  })

  output$pca_clicked_ui <- renderUI({
    if (is.null(clicked_id())) return(NULL)
    id <- clicked_id()
    div(style = 'display:grid; grid-template-columns: 110px 1fr; gap: 12px; align-items: center;',
        plotOutput('pca_clicked_plot', height = '110px'),
        div(strong(paste0('#', id, ' ', shoes_meta$category[id])),
            p(paste0('d = ', round(distances()[id], 2), ', rank ', sum(distances() < distances()[id]) + 1)),
            actionButton('pca_use_clicked', 'Search with this shoe', class = 'btn-primary btn-sm')))
  })

  output$pca_clicked_plot <- renderPlot({
    req(clicked_id())
    par(mar = c(0, 0, 0, 0))
    show_shoe(read_catalogue_shoe(clicked_id()))
  })

  observeEvent(input$pca_use_clicked, {
    updateNumericInput(session, 'pca_id', value = clicked_id())
    source_type('catalogue')
  })

  output$pca_dist_say <- renderText({
    paste0('The best match has scores close to yours on almost every PC, so its d is the smallest. ',
           'The map shows only 2 PCs, but d uses all K = ', K(), '.')
  })


  # ================= 6. PC의 의미 =================
  # 평균 + c x sd x 고유신발 (c = -2 ~ +2)
  output$pca_morph_plot <- renderPlot({
    j <- as.integer(input$pca_pc)
    par(mfrow = c(1, 5), mar = c(1, 1, 3, 1))
    for (c_val in c(-2, -1, 0, 1, 2)) {
      show_shoe(shoe_pca$center + c_val * shoe_pca$sdev[j] * shoe_pca$rotation[, j],
                if (c_val == 0) 'Average' else paste0(ifelse(c_val > 0, '+', ''), c_val, ' SD'))
    }
  }) |> bindCache(input$pca_pc)

  # 카테고리별 점수. PC를 바꿔도 축 범위는 그대로 (PC끼리 퍼진 정도 비교)
  output$pca_pc_box <- renderPlot({
    j <- as.integer(input$pca_pc)
    df <- data.frame(score = shoe_pca$x[, j], Category = shoes_meta$category)
    ggplot(df, aes(x = score, y = Category, fill = Category)) +
      geom_boxplot(alpha = 0.8, show.legend = FALSE, outlier.size = 0.5) +
      scale_fill_manual(values = cat_colors) +
      scale_x_continuous(breaks = seq(-15, 15, by = 5)) +
      coord_cartesian(xlim = c(-15, 15)) +      # 모든 PC에서 같은 축 (-15 ~ 15): 상자 너비를 바로 비교
      labs(x = paste0('PC', j, ' score'), y = NULL, title = paste0('PC', j, ' score by category')) +
      pca_theme
  }) |> bindCache(input$pca_pc)

  output$pca_pc_say <- renderText({
    j <- as.integer(input$pca_pc)
    medians <- tapply(shoe_pca$x[, j], shoes_meta$category, median)
    paste0('PC', j, ': ', pc_names[j], '. ', names(which.min(medians)), ' score lowest and ',
           names(which.max(medians)), ' highest. Your shoe scores ', round(all_scores()[j], 1), '.')
  })


  # ================= 7. 왜 PC1부터 =================
  output$pca_strip_plot <- renderPlot({
    lab <- data.frame(direction = factor(direction_names, levels = direction_names),
                      label = paste0('variance ', round(strip_var, 1)))
    ggplot(strip_df, aes(x = value, y = direction)) +
      geom_point(position = position_jitter(height = 0.22, width = 0, seed = 1), color = main_color, alpha = 0.25, size = 1.1) +
      geom_text(data = lab, aes(x = max(strip_df$value), y = direction, label = label), hjust = 1, vjust = -2, size = 4.5) +
      labs(x = 'Score', y = NULL) +
      pca_theme
  }) |> bindCache('strip')

  output$pca_strip_say <- renderText({
    paste0('Shoes spread out most along PC1, less along PC2, and less again along PC3. ',
           'The spread (variance) is the eigenvalue of each PC, so PCA orders PCs from the largest variance down: ',
           'PC1 is the direction where shoes differ the most.')
  })


  # ================= 8. K 선택 =================
  test_correct <- reactive({
    if (is.null(selfcheck)) return(NULL)
    k <- K()
    sum(sapply(selfcheck$pixels, function(px) find_matches(get_score(px, k), n = 1)$category) == selfcheck$category)
  })

  output$pca_k_cards <- renderUI({
    k <- K()
    cards <- list(
      metric_card(paste0('Variance kept (K = ', k, ')'), paste0(round(cumulative_var[k] * 100, 1), '%')),
      metric_card('Best match same category', paste0(round(match_rate_at(k) * 100), '%')),
      metric_card('Numbers per shoe', paste0(k, ' vs 4,096')))
    if (!is.null(selfcheck)) {
      cards <- c(cards, list(metric_card('Test photos correct', paste0(test_correct(), ' of ', nrow(selfcheck)))))
    }
    div(class = if (is.null(selfcheck)) 'pca-grid3' else 'pca-grid4', cards)
  })

  k_label <- function(x, y, text) {
    annotate('label', x = x, y = y, label = text, hjust = if (x > K_max * 0.6) 1.1 else -0.1,
             size = 4.2, fill = 'white', color = main_color, fontface = 'bold')
  }

  output$pca_cumvar_plot <- renderPlot({
    k <- K()
    y <- cumulative_var[k] * 100
    ggplot(data.frame(K = 1:K_max, v = cumulative_var[1:K_max] * 100), aes(K, v)) +
      geom_hline(yintercept = c(80, 90), linetype = 'dotted', color = 'grey50') +
      geom_line(color = main_color, linewidth = 1) +
      geom_vline(xintercept = k, linetype = 'dashed') +
      k_label(k, y, paste0(round(y, 1), '%')) +
      labs(title = 'Variance kept', x = 'K', y = '%') + pca_theme
  }) |> bindCache(K())

  output$pca_error_plot <- renderPlot({
    k <- K()
    y <- (1 - cumulative_var[k]) * 100
    ggplot() +
      geom_line(data = data.frame(K = 1:K_max, v = (1 - cumulative_var[1:K_max]) * 100), aes(K, v),
                color = 'grey60', linewidth = 1) +
      geom_point(data = data.frame(K = results$K_grid, v = results$rebuild_err * 100), aes(K, v),
                 color = main_color, size = 2.5) +
      geom_vline(xintercept = k, linetype = 'dashed') +
      k_label(k, y, paste0(round(y, 1), '%')) +
      labs(title = 'Rebuild error', subtitle = 'dots: measured, line: 100% - variance kept', x = 'K', y = '%') +
      pca_theme
  }) |> bindCache(K())

  output$pca_rate_plot <- renderPlot({
    k <- K()
    y <- match_rate_at(k) * 100
    ggplot(data.frame(K = results$K_grid, v = results$match_rate * 100), aes(K, v)) +
      geom_hline(yintercept = results$pixel_rate * 100, linetype = 'dotted') +
      annotate('text', x = K_max, y = results$pixel_rate * 100, label = 'all pixels', hjust = 1, vjust = 1.5, size = 4) +
      geom_line(color = main_color, linewidth = 1) + geom_point(color = main_color, size = 2) +
      geom_vline(xintercept = k, linetype = 'dashed') +
      k_label(k, y, paste0(round(y), '%')) +
      labs(title = 'Best match same category', x = 'K', y = '%') + pca_theme
  }) |> bindCache(K())

  output$pca_k_say <- renderText({
    paste0('Rebuild error = variance left out, so the dots sit on the line. The match rate stops rising at about K = ',
           rec_K, ' (', round(match_rate_at(rec_K) * 100), '%), close to using all 4,096 pixels (',
           round(results$pixel_rate * 100), '%). More PCs mostly add noise.')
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
    show_shoe(selected_shoe(), 'Your shoe')
    for (i in seq_len(n)) show_shoe(rebuild_shoe(s[1:km$K[i]]), paste0('K = ', km$K[i]))
    show_symbol('Best match\nwith K PCs', cex = 1.4)
    for (i in seq_len(n)) {
      show_shoe(rebuild_shoe(shoe_pca$x[km$id[i], 1:km$K[i]]),
                paste0('#', km$id[i], ' ', km$category[i], '\nd = ', round(km$distance[i], 2)), highlight = TRUE)
    }
  }) |> bindCache(shoe_key())

  output$pca_kmatch_say <- renderText({
    first <- kmatch()[1, ]
    paste0('At K = ', first$K, ' both shoes rebuild into almost the same blurry shape, so #', first$id, ' (',
           first$category, ') looks close. More PCs bring back details and the true look-alikes win. ',
           'd between scores = distance between these rebuilt pictures (eigenshoes are orthonormal).')
  })


  # ================= 10. 한계 =================
  robust <- reactive({
    changed <- transform_shoe(selected_shoe(), input$pca_transform)
    list(changed = changed, original = matches()[1, ],
         after = find_matches(get_score(changed, K()), exclude = catalogue_id(), n = 1))
  })

  output$pca_robust_plot <- renderPlot({
    r <- robust()
    par(mfrow = c(1, 4), mar = c(1, 1, 4.5, 1))
    show_shoe(selected_shoe(), 'Your shoe')
    show_shoe(read_catalogue_shoe(r$original$id), paste0('Best match\n#', r$original$id, ' ', r$original$category))
    show_shoe(r$changed, transform_labels[[input$pca_transform]])
    show_shoe(read_catalogue_shoe(r$after$id), paste0('Best match now\n#', r$after$id, ' ', r$after$category))
  }) |> bindCache(shoe_key(), K(), input$pca_transform)

  output$pca_robust_cards <- renderUI({
    type <- input$pca_transform
    div(class = 'pca-grid2', style = 'margin-top: 10px;',
        metric_card('All 2,000 shoes, original', paste0(round(results$robust[['original']] * 100), '% same category')),
        metric_card(paste0('All 2,000 shoes, ', tolower(transform_labels[[type]])),
                    paste0(round(results$robust[[type]] * 100), '% same category')))
  })

  output$pca_robust_say <- renderText({
    'PCA compares pixel positions, not shapes. A small change to the photo can change the best match. Photos should look like the catalogue: white background, side view, toe pointing left.'
  })


  # ================= 11. 신발 디자인하기 =================
  lapply(1:3, function(j) {
    output[[paste0('pca_design_lo_', j)]] <- renderPlot({
      par(mar = c(0, 0, 0, 0))
      show_shoe(shoe_pca$center - 2 * shoe_pca$sdev[j] * shoe_pca$rotation[, j])
    }) |> bindCache('lo', j)
    output[[paste0('pca_design_hi_', j)]] <- renderPlot({
      par(mar = c(0, 0, 0, 0))
      show_shoe(shoe_pca$center + 2 * shoe_pca$sdev[j] * shoe_pca$rotation[, j])
    }) |> bindCache('hi', j)
  })

  # 슬라이더(SD 단위) x 표준편차 = 점수. 효율: 끄는 동안은 기다렸다가 반영
  design_scores <- debounce(reactive({
    sapply(1:3, function(j) input[[paste0('pca_design_', j)]] * shoe_pca$sdev[j])
  }), 300)

  output$pca_design_plot <- renderPlot({
    s <- design_scores()
    m <- find_matches(s, n = 4)
    par(mfrow = c(1, 5), mar = c(1, 1, 4, 1))
    show_shoe(rebuild_shoe(s), 'Your design', highlight = TRUE)
    for (i in 1:4) {
      show_shoe(read_catalogue_shoe(m$id[i]), paste0('#', m$id[i], ' ', m$category[i], '\nd = ', round(m$distance[i], 2)))
    }
  }) |> bindCache(round(design_scores(), 3))

  observeEvent(input$pca_design_reset, {
    for (j in 1:3) updateSliderInput(session, paste0('pca_design_', j), value = 0)
  })
  observeEvent(input$pca_design_mine, {
    sd_units <- all_scores()[1:3] / shoe_pca$sdev[1:3]
    for (j in 1:3) updateSliderInput(session, paste0('pca_design_', j), value = round(min(max(sd_units[j], -3), 3), 1))
  })

  output$pca_design_say <- renderText({
    m <- find_matches(design_scores(), n = 1)
    paste0('Each slider adds score x eigenshoe to the average, the same formula as section 4. ',
           'Your design is closest to #', m$id, ' (', m$category, '). With only 3 scores it stays blurry, like K = 3 in section 9.')
  })



  # ================= 결론 =================
  output$pca_takeaways <- renderUI({
    worst <- names(which.min(results$robust[c('flip', 'shift', 'dark')]))
    tags$ol(
      tags$li(paste0(rec_K, ' scores per shoe keep ', round(cumulative_var[rec_K] * 100), '% of the variance and match ',
                     round(match_rate_at(rec_K) * 100), '% of the time (all pixels: ', round(results$pixel_rate * 100), '%).')),
      tags$li(paste0('PC1 is the direction of largest variance (', round(explained_var[1] * 100, 1),
                     '%). Each PC mixes features that change together.')),
      tags$li('Few PCs see only the rough shape; more PCs bring back details.'),
      tags$li(paste0('PCA compares pixel positions. "', transform_labels[[worst]], '" drops the match rate to ',
                     round(results$robust[[worst]] * 100), '%.'))
    )
  })
}
