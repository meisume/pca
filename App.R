# 팀 app.R에 PCA 탭을 붙이는 예시
library(shiny)
library(bslib)

source('pca_tab.R')   # pca_ui, pca_server

ui <- page_navbar(
  title = 'TAFS',
  fillable = FALSE,   # 중요: TRUE(기본값)면 그래프가 화면 높이에 맞춰 찌그러짐
  pca_ui,
  nav_panel('Data 1', 'Data 1 goes here'),
  nav_panel('Data 2', 'Data 2 goes here'),
  nav_panel('AI', 'AI goes here')
)

server <- function(input, output, session) {
  pca_server(input, output, session)
  # 다른 팀원 탭 server 함수도 여기에 추가
}

shinyApp(ui, server)
