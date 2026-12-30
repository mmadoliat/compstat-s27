# Two outputs that share one simulated sample (Lecture 17, reactivity)
# Run with: shiny::runApp("slides/apps/simulate")
library(shiny)

ui <- fluidPage(
  titlePanel("One sample, two outputs"),
  sidebarLayout(
    sidebarPanel(
      sliderInput("n", "Sample size:", min = 10, max = 500, value = 50),
      sliderInput("bins", "Bins:", min = 5, max = 40, value = 10)
    ),
    mainPanel(plotOutput("hist"), textOutput("mean"))
  )
)

server <- function(input, output, session) {
  x <- reactive(rnorm(input$n))          # one sample, shared by both outputs
  output$hist <- renderPlot({
    hist(x(), breaks = input$bins, main = sprintf("mean = %.3f", mean(x())))
  })
  output$mean <- renderText(sprintf("mean = %.3f", mean(x())))
}

shinyApp(ui, server)
