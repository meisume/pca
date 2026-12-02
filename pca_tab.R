# =====================================================================
# pca_tab.R  —  Project 3 PCA 탭 (한 페이지, 위에서 아래로 읽는 구조)
#
#   1 Choose a shoe              : 신발 고르기 + K (페이지 전체에서 하나)
#   2 Your most similar shoes    : 결과 (P2 Shoe Search)
#   3 How PCA describes your shoe: 평균 + 점수 x 고유신발 (P2 Step 1, 4, 5, 6 보완)
#   4 What does each PC mean?    : PC 의미 해석 + 신발 지도 (P2 Step 3, 4 보완)
#   5 Why is PC1 special?        : 최대 분산 방향 (P2 7-3 보완)
#   6 How many PCs do we need?   : K 선택 근거 (P2 분산 막대 + Step 6 보완)
#   7 How K changes the best match (P2 7-4 보완)
#   8 Where PCA struggles        : 한계 (P2에 없던 내용)
#   Takeaways
#
#   필요한 파일: shoes_meta.csv, shoe_pca_model.rds, shoe_images.rds,
#                pca_results.rds  (rds 3개는 prep_pca.R로 생성)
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

# 모든 ggplot 그래프에 같은 스타일 (글자 크게, 제목 굵게, 잔선 없이)
pca_theme <- theme_minimal(base_size = 15) +
  theme(plot.title    = element_text(face = 'bold', size = 16),
        plot.subtitle = element_text(color = 'grey40', size = 12),
        axis.title    = element_text(color = 'grey30'),
        panel.grid.minor = element_blank(),
        legend.text   = element_text(size = 13))

transform_labels <- c(flip  = 'Flip left-right',
                      shift = 'Shift 5 px right',
                      dark  = 'Make darker')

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
get_score <- function(pixels, K) {
  eigenshoes <- shoe_pca$rotation[, 1:K, drop = FALSE]
  as.vector(crossprod(eigenshoes, pixels - shoe_pca$center))
}

# 점수 K개 → 사진으로 복원: 평균 + 점수1 x 고유신발1 + ... (P2 Step 6과 같은 계산)
rebuild_shoe <- function(scores) {
  K <- length(scores)
  shoe_pca$center + as.vector(shoe_pca$rotation[, 1:K, drop = FALSE] %*% scores)
}

# 점수가 가장 가까운 신발 n개 (P2 7-4 closest_match 확장)
# 거리^2 = |S|^2 - 2 S.q + |q|^2  → |S|^2는 cum_sq로 미리 계산해둠
find_matches <- function(scores, exclude = NULL, n = 5) {
  K  <- length(scores)
  S  <- shoe_pca$x[, 1:K, drop = FALSE]
  d2 <- cum_sq[, K] - 2 * as.vector(S %*% scores) + sum(scores^2)
  if (!is.null(exclude)) d2[exclude] <- Inf          # 자기 자신은 추천하지 않음
  top <- order(d2)[1:n]
  data.frame(id = top, category = shoes_meta$category[top])
}

# K에서의 best match 카테고리 일치율 (prep에서 계산한 값 사이를 이어서 읽기)
match_rate_at <- function(K) {
  approx(results$K_grid, results$match_rate, xout = K, rule = 2)$y
}

# 카탈로그 신발 (PNG 대신 미리 묶어둔 shoe_images에서 꺼냄 → 빠름)
read_catalogue_shoe <- function(id) {
  as.integer(shoe_images[id, ]) / 255
}

# 사진 바꾸기 (섹션 8)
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
  title(main = title, cex.main = 1.35, font.main = 2, col.main = '#222222')
}

# 그림 사이의 +, = 기호
show_symbol <- function(symbol) {
  plot.new()
  text(0.5, 0.5, symbol, cex = 2.2, col = 'grey40')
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
# 2. UI
# ---------------------------------------------------------------------
pca_css <- "
.pca-page { max-width: 1150px; margin: 0 auto; padding: 12px 0 48px; font-size: 16px; line-height: 1.65; color: #222; }
.pca-sec { border: 1px solid #e4e6ea; border-radius: 14px; padding: 24px 28px; margin-bottom: 20px; background: #fff;
           box-shadow: 0 1px 3px rgba(0,0,0,0.04); }
.pca-sec h4 { font-size: 1.4rem; font-weight: 700; margin-bottom: 6px; display: flex; align-items: center; }
.pca-sec h5 { font-size: 1.05rem; font-weight: 600; color: #333; }
.pca-hero { background: #F6F3FC; border-color: #E4DAF4; }
.pca-hero h2 { font-size: 2.1rem; font-weight: 800; margin-bottom: 6px; }
.pca-hero p { font-size: 1.1rem; color: #333; max-width: 850px; }
.pca-num { display: inline-flex; flex: none; width: 30px; height: 30px; border-radius: 50%; background: #5B3A9E; color: #fff;
           font-size: 15px; font-weight: 700; align-items: center; justify-content: center; margin-right: 10px; }
.pca-sub { color: #555; font-size: 15px; margin-bottom: 14px; }
.pca-say { background: #F4F0FB; color: #3A2470; border-left: 4px solid #5B3A9E; border-radius: 0; padding: 12px 16px;
           margin-top: 16px; font-size: 15.5px; }
.pca-steps { display: grid; grid-template-columns: repeat(3, 1fr); gap: 12px; margin-top: 16px; }
.pca-step { background: #fff; border: 1px solid #E4DAF4; border-radius: 10px; padding: 12px 14px; font-weight: 600;
            display: flex; align-items: center; }
.pca-row { display: flex; gap: 20px; align-items: flex-end; flex-wrap: wrap; }
.pca-grid2 { display: grid; grid-template-columns: 1fr 1fr; gap: 16px; }
.pca-grid3 { display: grid; grid-template-columns: repeat(3, 1fr); gap: 16px; }
.pca-map { display: grid; grid-template-columns: 2fr 1fr; gap: 20px; align-items: start; }
.pca-metric { background: #F5F6F8; border-radius: 10px; padding: 12px 16px; }
.pca-metric-label { font-size: 14px; color: #555; }
.pca-metric-value { font-size: 28px; font-weight: 800; color: #5B3A9E; }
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


pca_ui <- nav_panel(
  'PCA',
  div(
    class = 'pca-page',
    tags$style(HTML(pca_css)),

    # ---- 소개 ----
    div(class = 'pca-sec pca-hero',
        h2('Shoe finder'),
        p(paste0('Pick or upload a shoe and we find the most similar shoes among ',
                 format(n_shoes, big.mark = ','), '. PCA turns each photo (',
                 format(n_pixels, big.mark = ','),
                 ' pixels) into a few numbers, and we compare those numbers.')),
        div(class = 'pca-steps',
            div(class = 'pca-step', span(class = 'pca-num', '1'), 'Choose a shoe'),
            div(class = 'pca-step', span(class = 'pca-num', '2'), 'See similar shoes'),
            div(class = 'pca-step', span(class = 'pca-num', '3'), 'Scroll down to see why'))
    ),

    # ---- 1. 신발 고르기 ----
    pca_section(
      1, 'Choose a shoe', 'Use one of the three options. Everything below updates for this shoe.',
      div(class = 'pca-row',
          actionButton('pca_random', 'Random shoe', icon = icon('shuffle'), class = 'mb-3'),
          fileInput('pca_upload', NULL, buttonLabel = 'Upload my photo',
                    placeholder = 'png or jpg', accept = c('.png', '.jpg', '.jpeg')),
          numericInput('pca_id', 'Catalogue number', value = 1, min = 1, max = n_shoes,
                       width = '170px')),
      sliderInput('pca_k', 'Number of PCs (K)', min = 1, max = K_max,
                  value = rec_K, step = 1, width = '100%'),
      p(class = 'pca-sub',
        paste0('One slider for the whole page. The default K = ', rec_K, ' is explained in section 6.'))
    ),

    # ---- 2. 결과 ----
    pca_section(
      2, 'Your most similar shoes', NULL,
      plotOutput('pca_matches_plot', height = '230px'),
      uiOutput('pca_photo_check'),
      pca_say('pca_match_say')
    ),

    # ---- 3. 점수의 의미 ----
    pca_section(
      3, 'How PCA describes your shoe',
      'Your shoe = average shoe + score 1 x eigenshoe 1 + score 2 x eigenshoe 2 + ...  (white = brighter, black = darker, gray = no change)',
      plotOutput('pca_decomp_plot', height = '210px'),
      pca_say('pca_decomp_say')
    ),

    # ---- 4. PC의 의미 ----
    pca_section(
      4, 'What does each PC mean?',
      'Start from the average shoe and move along one PC, from -2 to +2 standard deviations.',
      div(class = 'pca-pills',
          radioButtons('pca_pc', NULL, inline = TRUE,
                       choiceNames = paste0('PC', 1:5, ' (', round(explained_var[1:5] * 100, 1), '%)'),
                       choiceValues = 1:5)),
      plotOutput('pca_morph_plot', height = '190px'),
      div(class = 'pca-map',
          div(h5('Shoe map (click a dot)'),
              plotOutput('pca_map', height = '380px', click = 'pca_map_click')),
          div(h5('Scores by category'),
              plotOutput('pca_pc_box', height = '200px'),
              uiOutput('pca_clicked_ui'))),
      pca_say('pca_pc_say')
    ),

    # ---- 5. 왜 PC1인가 ----
    pca_section(
      5, 'Why is PC1 special?',
      paste0('We projected all ', format(n_shoes, big.mark = ','),
             ' shoes onto 100 random directions and onto PC1, and measured how spread out they are (variance).'),
      plotOutput('pca_random_plot', height = '260px'),
      pca_say('pca_random_say')
    ),

    # ---- 6. K 선택 ----
    pca_section(
      6, 'How many PCs do we need?', NULL,
      uiOutput('pca_k_cards'),
      br(),
      div(class = 'pca-grid3',
          plotOutput('pca_cumvar_plot', height = '260px'),
          plotOutput('pca_error_plot',  height = '260px'),
          plotOutput('pca_rate_plot',   height = '260px')),
      pca_say('pca_k_say')
    ),

    # ---- 7. K에 따라 바뀌는 best match ----
    pca_section(
      7, 'How K changes the best match',
      'The same shoe, searched with different numbers of PCs.',
      plotOutput('pca_kmatch_plot', height = '230px'),
      pca_say('pca_kmatch_say')
    ),

    # ---- 8. 한계 ----
    pca_section(
      8, 'Where PCA struggles',
      'Change your shoe photo slightly and search again.',
      div(class = 'pca-pills',
          radioButtons('pca_transform', NULL, inline = TRUE,
                       choiceNames = unname(transform_labels),
                       choiceValues = names(transform_labels))),
      plotOutput('pca_robust_plot', height = '230px'),
      uiOutput('pca_robust_cards'),
      pca_say('pca_robust_say')
    ),

    # ---- 결론 ----
    pca_section(NULL, 'Takeaways', NULL, uiOutput('pca_takeaways'))
  )
)


# ---------------------------------------------------------------------
# 3. Server
# ---------------------------------------------------------------------
pca_server <- function(input, output, session) {

  # ================= 고른 신발 (페이지 전체가 공유) =================

  source_type <- reactiveVal('catalogue')   # 'catalogue' 또는 'upload'

  observeEvent(input$pca_upload, source_type('upload'))
  observeEvent(input$pca_id, source_type('catalogue'), ignoreInit = TRUE)
  observeEvent(input$pca_random, {
    updateNumericInput(session, 'pca_id', value = sample(n_shoes, 1))
    source_type('catalogue')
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
    } else {
      read_catalogue_shoe(catalogue_id())
    }
  })

  K <- reactive(as.integer(input$pca_k))

  # 효율: 신발이 바뀔 때 300개 점수를 한 번만 계산하고, 섹션마다 필요한 만큼 잘라 씀
  # (P2에서는 get_score()를 출력마다 따로 호출)
  all_scores <- reactive(get_score(selected_shoe(), K_max))
  scores_K   <- reactive(all_scores()[1:K()])

  matches <- reactive(find_matches(scores_K(), exclude = catalogue_id()))


  # ================= 2. 결과 =================

  output$pca_matches_plot <- renderPlot({
    m <- matches()
    ranks <- c('Best match', '2nd', '3rd', '4th', '5th')
    par(mfrow = c(1, 6), mar = c(1, 1, 4, 1))
    show_shoe(selected_shoe(), 'Your shoe')
    for (i in 1:5) {
      show_shoe(read_catalogue_shoe(m$id[i]),
                paste0(ranks[i], '\n#', m$id[i], ' ', m$category[i]),
                highlight = (i == 1))
    }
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
                 'Try a plain white background, a side view, and the toe pointing left (see section 8).'))
    } else {
      p(class = 'pca-sub mt-2',
        paste0('Photo check: PCA describes this photo about as well as a typical catalogue shoe (worse than only ',
               pct, '% of them).'))
    }
  })

  output$pca_match_say <- renderText({
    m <- matches()
    msg <- paste0('Best match: #', m$id[1], ' (', m$category[1], ').')
    shoe_id <- catalogue_id()
    if (!is.null(shoe_id)) {
      actual <- shoes_meta$category[shoe_id]
      msg <- paste0(msg, if (m$category[1] == actual) ' Same category as your shoe.'
                         else paste0(' Your shoe is ', actual, ', so this is a miss.'))
    }
    paste0(msg, ' Across all catalogue shoes, with K = ', K(), ' the best match has the same category ',
           round(match_rate_at(K()) * 100), '% of the time (section 6).')
  })


  # ================= 3. 점수의 의미 =================

  output$pca_decomp_plot <- renderPlot({
    s <- scores_K()
    k <- length(s)
    n_show <- min(3, k)

    # 그림 목록: 평균 + PC1 + PC2 + PC3 (+ ...) = 복원 vs 내 신발
    items <- list(list('img', shoe_pca$center, 'Average shoe'))
    for (j in 1:n_show) {
      part <- s[j] * shoe_pca$rotation[, j]                # 점수 x 고유신발
      part_view <- 0.5 + part / (2 * max(abs(part)))       # 보기 좋게: 회색 = 0
      items <- c(items,
                 list(list('sym', '+')),
                 list(list('img', part_view, paste0('PC', j, ' x ', round(s[j], 1)))))
    }
    items <- c(items,
               list(list('sym', if (k > n_show) '+ ... =' else '=')),
               list(list('img', rebuild_shoe(s), paste0('Rebuilt (K = ', k, ')'))),
               list(list('sym', 'vs')),
               list(list('img', selected_shoe(), 'Your shoe')))

    widths <- sapply(items, function(it) if (it[[1]] == 'img') 3 else 1.3)
    layout(matrix(seq_along(items), nrow = 1), widths = widths)
    par(mar = c(1, 0.5, 3, 0.5))
    for (it in items) {
      if (it[[1]] == 'img') show_shoe(it[[2]], it[[3]]) else show_symbol(it[[2]])
    }
  })

  output$pca_decomp_say <- renderText({
    s <- scores_K()
    total <- sum((selected_shoe() - shoe_pca$center)^2)   # 내 신발이 평균과 다른 정도 전체
    kept  <- sum(s^2) / total                             # 그중 K개 점수가 설명하는 비율
    paste0('A score says how much of each eigenshoe is added to the average. Your shoe scores ',
           round(s[1], 1), ' on PC1',
           if (length(s) >= 2) paste0(' and ', round(s[2], 1), ' on PC2') else '',
           '. These ', length(s), ' scores capture ', round(kept * 100), '% of how your shoe differs from the average shoe.')
  })


  # ================= 4. PC의 의미 =================

  # 평균 + c x sd x 고유신발 (c = -2 ~ +2)  → PC를 따라 움직이면 신발이 어떻게 변하나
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
      geom_boxplot(alpha = 0.75, show.legend = FALSE, outlier.size = 0.6) +
      scale_fill_manual(values = cat_colors) +
      coord_flip() +
      labs(x = NULL, y = paste0('PC', j, ' score')) +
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
           'Your shoe scores ', round(all_scores()[j], 1), ' on PC', j, '.')
  })

  # 신발 지도 (P2 Step 3) + 클릭
  output$pca_map <- renderPlot({
    me <- data.frame(PC1 = all_scores()[1], PC2 = all_scores()[2])
    ggplot(map_df, aes(x = PC1, y = PC2, color = Category)) +
      geom_point(size = 1.3, alpha = 0.55) +
      geom_point(data = me, aes(x = PC1, y = PC2), inherit.aes = FALSE,
                 shape = 23, fill = '#FFD43B', color = 'black', stroke = 1.2, size = 6) +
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
      return(p(class = 'pca-sub', 'Click a dot on the map to see that shoe here. The yellow diamond is your shoe.'))
    }
    tagList(
      plotOutput('pca_clicked_plot', height = '150px'),
      actionButton('pca_use_clicked', 'Search with this shoe', class = 'btn-primary w-100')
    )
  })

  output$pca_clicked_plot <- renderPlot({
    req(clicked_id())
    id <- clicked_id()
    par(mar = c(0.5, 0.5, 2.5, 0.5))
    show_shoe(read_catalogue_shoe(id), paste0('#', id, ' ', shoes_meta$category[id]))
  })

  observeEvent(input$pca_use_clicked, {
    updateNumericInput(session, 'pca_id', value = clicked_id())
    source_type('catalogue')
    showNotification(paste0('Now searching with shoe #', clicked_id(), '. Scroll up to see the matches.'))
  })


  # ================= 5. 왜 PC1인가 =================

  output$pca_random_plot <- renderPlot({
    df <- data.frame(variance = results$random_var)
    pcs <- data.frame(variance = results$pc_var[1:2], label = c('PC1', 'PC2'))
    ggplot(df, aes(x = variance)) +
      geom_histogram(bins = 20, fill = 'grey70') +
      geom_vline(data = pcs, aes(xintercept = variance), color = main_color, linewidth = 1) +
      geom_text(data = pcs, aes(x = variance, y = Inf, label = label),
                color = main_color, vjust = 1.5, hjust = -0.2) +
      labs(x = 'Variance of the shoes along a direction', y = 'Number of random directions') +
      pca_theme
  })

  output$pca_random_say <- renderText({
    ratio <- results$pc_var[1] / max(results$random_var)
    paste0('The gray bars are 100 random directions; all of them are bunched near zero. ',
           'PC1 spreads the shoes out ', round(ratio), ' times more than the best random direction. ',
           'PCA picks PC1 as the direction where shoes differ the most, then PC2 as the next one at a right angle to PC1, and so on.')
  })


  # ================= 6. K 선택 =================

  output$pca_k_cards <- renderUI({
    k <- K()
    div(class = 'pca-grid3',
        metric_card(paste0('Variance kept with K = ', k), paste0(round(cumulative_var[k] * 100, 1), '%')),
        metric_card('Best match has the same category', paste0(round(match_rate_at(k) * 100), '%')),
        metric_card('Numbers per shoe', paste0(k, ' instead of ', format(n_pixels, big.mark = ','))))
  })

  output$pca_cumvar_plot <- renderPlot({
    df <- data.frame(K = 1:K_max, kept = cumulative_var[1:K_max] * 100)
    ggplot(df, aes(x = K, y = kept)) +
      geom_hline(yintercept = c(80, 90), linetype = 'dotted', color = 'grey50') +
      geom_line(color = main_color, linewidth = 1) +
      geom_vline(xintercept = K(), linetype = 'dashed') +
      labs(title = 'Variance kept', x = 'K', y = '%') +
      pca_theme
  })

  output$pca_error_plot <- renderPlot({
    line_df <- data.frame(K = 1:K_max, left_out = (1 - cumulative_var[1:K_max]) * 100)
    dot_df  <- data.frame(K = results$K_grid, error = results$rebuild_err * 100)
    ggplot() +
      geom_line(data = line_df, aes(x = K, y = left_out), color = 'grey60', linewidth = 1) +
      geom_point(data = dot_df, aes(x = K, y = error), color = main_color, size = 2.5) +
      geom_vline(xintercept = K(), linetype = 'dashed') +
      labs(title = 'Rebuild error',
           subtitle = 'dots: measured on rebuilt photos\nline: 100% - variance kept',
           x = 'K', y = '% of total') +
      pca_theme
  })

  output$pca_rate_plot <- renderPlot({
    df <- data.frame(K = results$K_grid, rate = results$match_rate * 100)
    ggplot(df, aes(x = K, y = rate)) +
      geom_hline(yintercept = results$pixel_rate * 100, linetype = 'dotted') +
      annotate('text', x = K_max, y = results$pixel_rate * 100, label = 'all pixels',
               hjust = 1, vjust = -0.5, size = 3.8) +
      geom_line(color = main_color, linewidth = 1) +
      geom_point(color = main_color, size = 2) +
      geom_vline(xintercept = K(), linetype = 'dashed') +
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


  # ================= 7. K에 따라 바뀌는 best match =================

  K_compare <- sort(unique(c(3, 10, rec_K, K_max)))

  kmatch <- reactive({
    s <- all_scores()
    ids <- sapply(K_compare, function(k) find_matches(s[1:k], exclude = catalogue_id(), n = 1)$id)
    data.frame(K = K_compare, id = ids, category = shoes_meta$category[ids])
  })

  output$pca_kmatch_plot <- renderPlot({
    km <- kmatch()
    par(mfrow = c(1, nrow(km) + 1), mar = c(1, 1, 4, 1))
    show_shoe(selected_shoe(), 'Your shoe')
    for (i in seq_len(nrow(km))) {
      show_shoe(read_catalogue_shoe(km$id[i]),
                paste0('K = ', km$K[i], '\n#', km$id[i], ' ', km$category[i]))
    }
  })

  output$pca_kmatch_say <- renderText({
    km <- kmatch()
    paste0('Best match by K: ',
           paste0('K = ', km$K, ' -> ', km$category, collapse = ', '), '. ',
           'With very few PCs only the rough outline (height, overall darkness) is compared, ',
           'so a different kind of shoe can look closest. More PCs add finer details.')
  })


  # ================= 8. 한계 =================

  robust <- reactive({
    type <- input$pca_transform
    changed <- transform_shoe(selected_shoe(), type)
    list(
      changed  = changed,
      original = find_matches(scores_K(), exclude = catalogue_id(), n = 1),
      after    = find_matches(get_score(changed, K()), exclude = catalogue_id(), n = 1)
    )
  })

  output$pca_robust_plot <- renderPlot({
    r <- robust()
    par(mfrow = c(1, 4), mar = c(1, 1, 4, 1))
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


  # ================= 결론 =================

  output$pca_takeaways <- renderUI({
    rec_rate <- match_rate_at(rec_K)
    worst <- names(which.min(results$robust[c('flip', 'shift', 'dark')]))
    tags$ol(
      tags$li(paste0(rec_K, ' numbers per shoe keep ', round(cumulative_var[rec_K] * 100), '% of the variance and find a same-category best match ',
                     round(rec_rate * 100), '% of the time (all ', format(n_pixels, big.mark = ','), ' pixels: ',
                     round(results$pixel_rate * 100), '%).')),
      tags$li(paste0('PC1 is the direction where shoes differ the most (', round(explained_var[1] * 100, 1),
                     '% of the variance); section 4 shows what that difference looks like.')),
      tags$li(paste0('PCA works on pixel positions, so photos must be taken like the catalogue. "',
                     transform_labels[[worst]], '" drops the match rate to ',
                     round(results$robust[[worst]] * 100), '%.'))
    )
  })
}
