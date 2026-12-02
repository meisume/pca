# =====================================================================
# pca_tab.R  —  Project 3 PCA 탭
#
#   상황: 신발 쇼핑몰의 "비슷한 신발 찾기" 기능
#     - 사용자가 신발을 고르거나 사진을 올리면 → 비슷한 신발 5개 추천
#     - 사진 1장 = 4096개 픽셀 → PCA로 K개 숫자만 남겨서 비교
#
#   구조: PCA 탭 1개 = 왼쪽 사이드바(신발 선택, K) + 하위 탭 3개
#     1) Find similar shoes        : 실제 사용 (추천)
#     2) What makes shoes different? : PC가 무슨 의미인지 해석
#     3) How many PCs?             : K를 몇으로 할지 근거
#
#   필요한 파일: shoes/ 폴더, shoes_meta.csv,
#                shoe_pca_model.rds, pca_accuracy.rds (prep_pca.R로 생성)
#                our_shoes/ 폴더 (팀원 사진, 없으면 자동으로 메뉴에서 빠짐)
# =====================================================================
library(shiny)
library(bslib)
library(ggplot2)
library(png)
library(jpeg)


# ---------------------------------------------------------------------
# 0. 앱이 켜질 때 한 번만 읽기 (PCA를 다시 계산하지 않아서 빠름)
# ---------------------------------------------------------------------
shoe_pca   <- readRDS('shoe_pca_model.rds')
accuracy   <- readRDS('pca_accuracy.rds')
shoes_meta <- read.csv('shoes_meta.csv')

n_shoes  <- nrow(shoe_pca$x)            # 2000
K_max    <- ncol(shoe_pca$x)            # 300
n_pixels <- length(shoe_pca$center)     # 4096

# P2에서는 summary(shoe_pca)를 썼는데, 300개만 남겨서 저장했으므로 sdev로 직접 계산
explained_var  <- shoe_pca$sdev^2 / sum(shoe_pca$sdev^2)
cumulative_var <- cumsum(explained_var)

# 추천 K: 정확도가 최고값에서 1%p 이내인 K 중 가장 작은 값
recommended_K <- min(accuracy$K_grid[accuracy$accuracy >= max(accuracy$accuracy) - 0.01])

# P2와 같은 카테고리 색
cat_colors <- c(
  'Boots'    = '#E76F51',
  'Sandals'  = '#2A9D8F',
  'Shoes'    = '#457B9D',
  'Slippers' = '#9B5DE5'
)

# 팀원 사진 (our_shoes 폴더가 없으면 메뉴에 안 보임)
our_files <- list.files('our_shoes', pattern = '\\.(png|jpg|jpeg)$', ignore.case = TRUE)
photo_sources <- c('Catalogue', 'Upload')
if (length(our_files) > 0) photo_sources <- c(photo_sources, 'Our shoes')


# ---------------------------------------------------------------------
# 1. 도우미 함수
# ---------------------------------------------------------------------

# 사진(4096 픽셀) → 처음 K개 PC 점수
get_score <- function(pixels, K) {
  eigenshoes <- shoe_pca$rotation[, 1:K, drop = FALSE]
  as.vector(crossprod(eigenshoes, pixels - shoe_pca$center))
}

# K개 PC 점수 → 다시 사진으로 복원 (P2 Step 6과 같은 계산)
rebuild_shoe <- function(scores) {
  K <- length(scores)
  eigenshoes <- shoe_pca$rotation[, 1:K, drop = FALSE]
  shoe_pca$center + as.vector(eigenshoes %*% scores)
}

# 64x64 사진 그리기 (P2의 plot(as.raster(...)) 방식)
show_shoe <- function(pixels, title = '') {
  pixels <- pmin(pmax(pixels, 0), 1)
  plot(as.raster(matrix(pixels, 64, 64)))
  title(main = title, cex.main = 1.1, font.main = 1)
}

# 카탈로그 신발 읽기
read_catalogue_shoe <- function(id) {
  as.vector(readPNG(sprintf('shoes/%04d.png', id)))
}

# 사용자 사진 → 카탈로그와 같은 64x64 흑백
# (P2 Shoe Search에 이미 업로드 처리 함수가 있다면 그걸로 바꿔도 됨)
photo_to_pixels <- function(path, name = path) {
  ext <- tolower(tools::file_ext(name))
  img <- if (ext == 'png') readPNG(path) else readJPEG(path)

  # 컬러 → 흑백, 투명한 부분은 흰색으로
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

  # 정사각형이 되도록 흰 여백 추가 (늘어나서 찌그러지지 않게)
  h <- nrow(img); w <- ncol(img); s <- max(h, w)
  square <- matrix(1, s, s)
  top  <- (s - h) %/% 2
  left <- (s - w) %/% 2
  square[top + 1:h, left + 1:w] <- img

  # 64 x 64로 줄이기
  if (s < 64) {                       # 아주 작은 사진은 늘리기
    idx <- ceiling(seq_len(64) * s / 64)
    return(as.vector(square[idx, idx]))
  }
  bin <- ceiling(seq_len(s) * 64 / s)  # 각 픽셀이 64칸 중 몇 번째 칸에 들어가는지
  A <- outer(1:64, bin, '==') * 1
  A <- A / rowSums(A)                  # 같은 칸의 픽셀들을 평균
  as.vector(A %*% square %*% t(A))
}


# ---------------------------------------------------------------------
# 2. UI
# ---------------------------------------------------------------------
pca_ui <- nav_panel(
  'PCA',

  layout_sidebar(

    # ---- 왼쪽: 세 하위 탭이 함께 쓰는 입력 ----
    sidebar = sidebar(
      width = 300,

      h5('1. Pick a shoe'),
      radioButtons('pca_source', NULL, choices = photo_sources, inline = TRUE),

      conditionalPanel(
        "input.pca_source == 'Catalogue'",
        numericInput('pca_id', paste0('Catalogue id (1-', n_shoes, ')'),
                     value = 1, min = 1, max = n_shoes)
      ),
      conditionalPanel(
        "input.pca_source == 'Upload'",
        fileInput('pca_upload', 'Upload a shoe photo (png / jpg)',
                  accept = c('.png', '.jpg', '.jpeg')),
        helpText('Best results: plain white background, side view, toe pointing left.')
      ),
      conditionalPanel(
        "input.pca_source == 'Our shoes'",
        selectInput('pca_our', 'Photo taken by our team', choices = our_files)
      ),

      plotOutput('pca_sidebar_shoe', height = '160px'),

      hr(),

      h5('2. Choose K'),
      sliderInput('pca_k', 'Number of PCs (K)',
                  min = 1, max = K_max, value = recommended_K, step = 1),
      helpText(paste0('Recommended K = ', recommended_K,
                      '. See "How many PCs?" for why.'))
    ),

    # ---- 오른쪽: 하위 탭 3개 ----
    navset_card_tab(
      id = 'pca_subtabs',

      # ===== 하위 탭 1: 실제 사용 =====
      nav_panel(
        'Find similar shoes',

        p(class = 'text-muted',
          'Found a shoe you like? We compare it with 2,000 catalogue shoes using only K numbers per shoe, and show the 5 closest ones.'),

        uiOutput('pca_guess'),
        uiOutput('pca_quality'),

        layout_columns(
          col_widths = c(4, 8),
          div(h5('Your shoe → what PCA keeps'),
              plotOutput('pca_query_plot', height = '230px')),
          div(h5('Top 5 similar shoes'),
              plotOutput('pca_top5_plot', height = '230px'))
        ),

        # P2 Explain PCA의 Step 1~5를 접었다 펼 수 있는 설명으로
        accordion(
          open = FALSE,
          accordion_panel(
            'How does the search work?',
            layout_columns(
              col_widths = c(4, 4, 4),
              div(h6('Step 1. Average shoe'),
                  plotOutput('pca_avg_plot', height = '200px')),
              div(h6('Step 2. Your shoe - average'),
                  plotOutput('pca_diff_plot', height = '200px'),
                  p(class = 'text-muted small',
                    'White: brighter than average | Black: darker than average')),
              div(h6('Step 3. Your shoe as K numbers'),
                  tableOutput('pca_scores_table'),
                  textOutput('pca_scores_note'))
            ),
            p('Step 4. We measure the distance between these K numbers and those of every catalogue shoe. The 5 smallest distances are the recommendations, and their most common category is our guess.')
          )
        )
      ),

      # ===== 하위 탭 2: PC 해석 =====
      nav_panel(
        'What makes shoes different?',

        p(class = 'text-muted',
          'Each PC is one direction in which shoes differ. Pick a PC and see how the average shoe changes as we move along it.'),

        selectInput('pca_pc', 'PC to explore', choices = 1:10, selected = 1, width = '200px'),
        plotOutput('pca_morph_plot', height = '200px'),

        layout_columns(
          col_widths = c(6, 6),
          plotOutput('pca_pc_box', height = '260px'),
          div(br(), br(), textOutput('pca_pc_text'))
        ),

        hr(),

        h5('Shoe map'),
        p(class = 'text-muted',
          'Every dot is a catalogue shoe; the yellow diamond is your shoe. Click a dot to see that shoe.'),
        layout_columns(
          col_widths = c(3, 3),
          selectInput('pca_map_x', 'X axis', choices = 1:10, selected = 1),
          selectInput('pca_map_y', 'Y axis', choices = 1:10, selected = 2)
        ),
        layout_columns(
          col_widths = c(8, 4),
          plotOutput('pca_map', height = '420px', click = 'pca_map_click'),
          uiOutput('pca_clicked_ui')
        ),

        hr(),

        h5('Average shoe of each category'),
        plotOutput('pca_cat_avg', height = '200px')
      ),

      # ===== 하위 탭 3: K 결정 =====
      nav_panel(
        'How many PCs?',

        p(class = 'text-muted',
          'Fewer PCs = smaller and faster, but less detail. These charts show where the trade-off is.'),

        uiOutput('pca_k_summary'),

        layout_columns(
          col_widths = c(6, 6),
          plotOutput('pca_var_plot', height = '320px'),
          plotOutput('pca_acc_plot', height = '320px')
        ),
        p(class = 'text-muted small',
          'Accuracy: for each catalogue shoe we hid it, found its 5 most similar shoes using K PCs, and checked whether their most common category was correct (leave-one-out over 2,000 shoes).'),

        hr(),

        h5('Your shoe rebuilt with different K'),
        plotOutput('pca_rebuild_plot', height = '220px')
      )
    )
  )
)


# ---------------------------------------------------------------------
# 3. Server
# ---------------------------------------------------------------------
pca_server <- function(input, output, session) {

  # ================= 공통: 사용자가 고른 신발 =================

  # 카탈로그에서 골랐을 때만 id, 아니면 NULL
  catalogue_id <- reactive({
    if (input$pca_source != 'Catalogue') return(NULL)
    id <- input$pca_id
    validate(need(!is.na(id) && id >= 1 && id <= n_shoes,
                  paste0('Enter a catalogue id between 1 and ', n_shoes, '.')))
    as.integer(id)
  })

  # 고른 신발의 4096 픽셀 (세 하위 탭이 모두 이걸 사용)
  selected_shoe <- reactive({
    if (input$pca_source == 'Catalogue') {
      read_catalogue_shoe(catalogue_id())
    } else if (input$pca_source == 'Upload') {
      validate(need(input$pca_upload, 'Upload a photo on the left to start.'))
      photo_to_pixels(input$pca_upload$datapath, input$pca_upload$name)
    } else {
      req(input$pca_our)
      photo_to_pixels(file.path('our_shoes', input$pca_our))
    }
  })

  K <- reactive(as.integer(input$pca_k))

  selected_scores <- reactive(get_score(selected_shoe(), K()))

  output$pca_sidebar_shoe <- renderPlot({
    par(mar = c(0, 0, 0, 0))
    show_shoe(selected_shoe())
  })


  # ================= 하위 탭 1: Find similar shoes =================

  # 가장 가까운 5개 (P2 7-4 closest_match를 5개로 확장)
  matches <- reactive({
    scores    <- shoe_pca$x[, 1:K(), drop = FALSE]
    distances <- sqrt(rowSums(sweep(scores, 2, selected_scores())^2))

    shoe_id <- catalogue_id()
    if (!is.null(shoe_id)) distances[shoe_id] <- Inf   # 자기 자신은 추천하지 않음

    top <- order(distances)[1:5]
    data.frame(id = top,
               category = shoes_meta$category[top],
               distance = distances[top])
  })

  # 5개 중 다수결 → 예상 카테고리
  output$pca_guess <- renderUI({
    votes <- table(matches()$category)
    guess <- names(which.max(votes))
    msg <- paste0('Looks like ', guess, ' (', max(votes), ' of the 5 similar shoes are ', guess, ')')

    shoe_id <- catalogue_id()
    if (!is.null(shoe_id)) {
      actual <- shoes_meta$category[shoe_id]
      msg <- paste0(msg, ' — actual: ', actual,
                    ifelse(guess == actual, ' (correct)', ' (wrong)'))
    }
    h4(msg)
  })

  # 업로드한 사진이 카탈로그와 너무 다르면 경고
  # (재구성 오차가 카탈로그 신발 중 몇 %보다 큰지)
  output$pca_quality <- renderUI({
    k <- K()
    rebuilt  <- rebuild_shoe(selected_scores())
    my_error <- sum((selected_shoe() - rebuilt)^2)

    catalogue_error <- shoe_pca$total_sq - rowSums(shoe_pca$x[, 1:k, drop = FALSE]^2)
    pct <- round(mean(catalogue_error < my_error) * 100)

    if (pct >= 95) {
      div(class = 'alert alert-warning',
          strong('This photo looks unusual for our catalogue. '),
          paste0('PCA describes it worse than ', pct,
                 '% of catalogue shoes, so the recommendations may be less reliable. ',
                 'Try a plain white background, a side view and the toe pointing left.'))
    } else {
      p(class = 'text-muted small',
        paste0('Photo check: PCA describes this shoe as well as a typical catalogue shoe (harder than only ',
               pct, '% of them).'))
    }
  })

  output$pca_query_plot <- renderPlot({
    par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
    show_shoe(selected_shoe(), 'Your shoe')
    show_shoe(rebuild_shoe(selected_scores()), paste0('K = ', K()))
  })

  output$pca_top5_plot <- renderPlot({
    m <- matches()
    par(mfrow = c(1, 5), mar = c(1, 1, 4, 1))
    for (i in 1:5) {
      show_shoe(read_catalogue_shoe(m$id[i]),
                paste0('#', m$id[i], ' ', m$category[i],
                       '\ndistance ', round(m$distance[i], 2)))
    }
  })

  # 접힌 설명 (P2 Step 1, 2, 5)
  output$pca_avg_plot <- renderPlot({
    par(mar = c(0, 0, 0, 0))
    show_shoe(shoe_pca$center)
  })

  output$pca_diff_plot <- renderPlot({
    par(mar = c(0, 0, 0, 0))
    difference <- selected_shoe() - shoe_pca$center
    show_shoe((difference + 1) / 2)
  })

  output$pca_scores_table <- renderTable({
    scores <- selected_scores()
    n_show <- min(length(scores), 10)
    data.frame(PC = paste0('PC', 1:n_show), Score = round(scores[1:n_show], 2))
  })

  output$pca_scores_note <- renderText({
    if (K() > 10) paste0('(first 10 of ', K(), ' shown)') else ''
  })


  # ================= 하위 탭 2: What makes shoes different? =================

  # 평균 신발 + c * sd * PCj  (c = -2 ~ +2)
  output$pca_morph_plot <- renderPlot({
    j <- as.integer(input$pca_pc)
    par(mfrow = c(1, 5), mar = c(1, 1, 3, 1))

    for (c_val in c(-2, -1, 0, 1, 2)) {
      shoe <- shoe_pca$center + c_val * shoe_pca$sdev[j] * shoe_pca$rotation[, j]
      label <- if (c_val == 0) 'Average' else paste0(ifelse(c_val > 0, '+', ''), c_val, ' SD')
      show_shoe(shoe, label)
    }
  })

  # 카테고리별 PCj 점수 분포
  output$pca_pc_box <- renderPlot({
    j <- as.integer(input$pca_pc)
    df <- data.frame(score = shoe_pca$x[, j], Category = shoes_meta$category)

    ggplot(df, aes(x = Category, y = score, fill = Category)) +
      geom_boxplot(alpha = 0.7, show.legend = FALSE) +
      scale_fill_manual(values = cat_colors) +
      coord_flip() +
      labs(x = NULL, y = paste0('PC', j, ' score'),
           title = paste0('Which shoes score high on PC', j, '?')) +
      theme_minimal(base_size = 13)
  })

  output$pca_pc_text <- renderText({
    j <- as.integer(input$pca_pc)
    medians <- tapply(shoe_pca$x[, j], shoes_meta$category, median)
    paste0('PC', j, ' explains ', round(explained_var[j] * 100, 1),
           '% of the differences between shoes. ',
           names(which.max(medians)), ' sit on the + side and ',
           names(which.min(medians)), ' on the - side, ',
           'so moving right in the pictures above makes a shoe look more like ',
           names(which.max(medians)), '.')
  })

  # Shoe map (P2 Step 3에서 축 선택 + 클릭 추가)
  map_df <- reactive({
    data.frame(
      id = seq_len(n_shoes),
      x  = shoe_pca$x[, as.integer(input$pca_map_x)],
      y  = shoe_pca$x[, as.integer(input$pca_map_y)],
      Category = shoes_meta$category
    )
  })

  output$pca_map <- renderPlot({
    xj <- as.integer(input$pca_map_x)
    yj <- as.integer(input$pca_map_y)

    p <- ggplot(map_df(), aes(x = x, y = y, color = Category)) +
      geom_point(size = 1.3, alpha = 0.6) +
      scale_color_manual(values = cat_colors) +
      labs(x = paste0('PC', xj), y = paste0('PC', yj)) +
      theme_minimal(base_size = 13)

    # 내 신발 (사진이 아직 없으면 생략)
    my_scores <- tryCatch(get_score(selected_shoe(), 10), error = function(e) NULL)
    if (!is.null(my_scores)) {
      p <- p + geom_point(
        data = data.frame(x = my_scores[xj], y = my_scores[yj]),
        aes(x = x, y = y), inherit.aes = FALSE,
        shape = 23, fill = '#FFD43B', color = 'black', stroke = 1.2, size = 6
      )
    }
    p
  })

  clicked_id <- reactiveVal(NULL)

  observeEvent(input$pca_map_click, {
    hit <- nearPoints(map_df(), input$pca_map_click,
                      xvar = 'x', yvar = 'y', maxpoints = 1, threshold = 10)
    if (nrow(hit) > 0) clicked_id(hit$id)
  })

  output$pca_clicked_ui <- renderUI({
    if (is.null(clicked_id())) {
      return(p(class = 'text-muted', 'Click a dot on the map to see that shoe here.'))
    }
    tagList(
      plotOutput('pca_clicked_plot', height = '220px'),
      actionButton('pca_use_clicked', 'Find shoes similar to this one',
                   class = 'btn-primary w-100')
    )
  })

  output$pca_clicked_plot <- renderPlot({
    req(clicked_id())
    id <- clicked_id()
    par(mar = c(1, 1, 3, 1))
    show_shoe(read_catalogue_shoe(id), paste0('#', id, ' ', shoes_meta$category[id]))
  })

  # 버튼 누르면 → 그 신발로 바꾸고 하위 탭 1로 이동
  observeEvent(input$pca_use_clicked, {
    updateRadioButtons(session, 'pca_source', selected = 'Catalogue')
    updateNumericInput(session, 'pca_id', value = clicked_id())
    nav_select('pca_subtabs', 'Find similar shoes')
  })

  # 카테고리별 평균 신발
  output$pca_cat_avg <- renderPlot({
    par(mfrow = c(1, 4), mar = c(1, 1, 3, 1))
    for (ct in names(cat_colors)) {
      avg_scores <- colMeans(shoe_pca$x[shoes_meta$category == ct, , drop = FALSE])
      show_shoe(rebuild_shoe(avg_scores), ct)
    }
  })


  # ================= 하위 탭 3: How many PCs? =================

  output$pca_k_summary <- renderUI({
    k <- K()
    acc_k <- approx(accuracy$K_grid, accuracy$accuracy, xout = k, rule = 2)$y

    div(class = 'alert alert-light',
        strong(paste0('With K = ', k, ': ')),
        paste0('keeps ', round(cumulative_var[k] * 100, 1), '% of the variance, ',
               'guesses the category right about ', round(acc_k * 100), '% of the time ',
               '(all ', format(n_pixels, big.mark = ','), ' pixels: ',
               round(accuracy$pixel_accuracy * 100), '%), ',
               'and stores each shoe as ', k, ' numbers instead of ',
               format(n_pixels, big.mark = ','), ' (', round(n_pixels / k), 'x smaller).'),
        br(),
        paste0('We use K = ', recommended_K,
               ' by default: the smallest K whose accuracy is within 1 percentage point of the best.'))
  })

  output$pca_var_plot <- renderPlot({
    df <- data.frame(K = 1:K_max, cum = cumulative_var[1:K_max] * 100)

    ggplot(df, aes(x = K, y = cum)) +
      geom_line(linewidth = 1) +
      geom_vline(xintercept = K(), linetype = 'dashed') +
      annotate('point', x = K(), y = cumulative_var[K()] * 100, size = 3) +
      labs(x = 'Number of PCs (K)', y = 'Variance kept (%)',
           title = 'How much of the picture is kept?') +
      theme_minimal(base_size = 13)
  })

  output$pca_acc_plot <- renderPlot({
    df <- data.frame(K = accuracy$K_grid, acc = accuracy$accuracy * 100)
    pixel_acc <- accuracy$pixel_accuracy * 100

    ggplot(df, aes(x = K, y = acc)) +
      geom_line(linewidth = 1) +
      geom_point(size = 2) +
      geom_hline(yintercept = pixel_acc, linetype = 'dotted') +
      annotate('text', x = max(df$K), y = pixel_acc, label = 'All pixels',
               hjust = 1, vjust = -0.5) +
      geom_vline(xintercept = K(), linetype = 'dashed') +
      labs(x = 'Number of PCs (K)', y = 'Category guessed correctly (%)',
           title = 'How good are the recommendations?') +
      theme_minimal(base_size = 13)
  })

  # P2 Step 6 (복원) — 고정 K 몇 개와 비교
  output$pca_rebuild_plot <- renderPlot({
    Ks <- sort(unique(c(1, 10, recommended_K, K_max)))
    all_scores <- get_score(selected_shoe(), K_max)

    par(mfrow = c(1, length(Ks) + 1), mar = c(1, 1, 3, 1))
    show_shoe(selected_shoe(), 'Original')
    for (k in Ks) show_shoe(rebuild_shoe(all_scores[1:k]), paste0('K = ', k))
  })
}
