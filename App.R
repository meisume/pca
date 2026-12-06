ui <- page_navbar(
  title = 'TAFS',
  fillable = FALSE,
  theme = bs_theme(...),
  pca_ui                       # PCA 탭 하나만
)
server <- function(input, output, session) {
  pca_server(input, output, session)
}
