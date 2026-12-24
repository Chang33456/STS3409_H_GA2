# ==============================================================================
# Standalone ShinyR Launcher for Person 1 (Hypothesis Testing & ANOVA Demo)
# Run directly in RStudio via "Run App"
# ==============================================================================
library(shiny)

source("GA2_ANOVA_Engine.R")

climate_bundle <- load_ga2_climate_data()

ui <- navbarPage(
  title = "STS3409 GA2 | Vietnam Climate Inference (1950-2014)",
  tabPanel(
    title = "Hypothesis Testing & ANOVA",
    anova_ui("anova_main")
  )
)

server <- function(input, output, session) {
  anova_server(
    id          = "anova_main",
    daily_data  = climate_bundle$daily,
    annual_data = climate_bundle$annual
  )
}

shinyApp(ui = ui, server = server)