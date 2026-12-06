library(shiny)
library(bslib)

source('pca_tab.R')   # pca_ui, pca_server

ui <- page_navbar(
  title = 'TAFS',
  fillable = FALSE,   
  theme = bs_theme(
    version = 5,
    primary = '#5B3A9E',
    base_font = font_collection(font_google('Inter'), 'system-ui', 'sans-serif'),
    heading_font = font_collection(font_google('Inter'), 'system-ui', 'sans-serif')
  ),
  pca_ui
)

server <- function(input, output, session) {
  pca_server(input, output, session)
}

shinyApp(ui, server)
