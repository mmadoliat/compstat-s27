# Hello Shiny: one input, one output (Lecture 17)
# Run with: shiny::runApp("slides/apps/hello")
library(shiny)

ui <- fluidPage(
  titlePanel("Hello Shiny"),
  sidebarLayout(
    sidebarPanel(
      sliderInput("obs", "Observations:", min = 1, max = 100, value = 50)
    ),
    mainPanel(plotOutput("distPlot"))
  )
)

server <- function(input, output, session) {
  output$distPlot <- renderPlot({
    hist(rnorm(input$obs))
  })
}

shinyApp(ui, server)
