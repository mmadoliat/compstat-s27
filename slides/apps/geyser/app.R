# Old Faithful explorer: number of bins and bandwidth (Lecture 17)
# Run with: shiny::runApp("slides/apps/geyser")
library(shiny)

ui <- fluidPage(
  titlePanel("Old Faithful explorer"),
  selectInput("n_breaks", "Number of bins (approximate):",
              choices = c(10, 20, 35, 50), selected = 20),
  checkboxInput("individual_obs", "Show individual observations"),
  checkboxInput("density", "Show density estimate"),
  plotOutput("main_plot", height = "300px"),
  conditionalPanel(                      # shown only if the box is checked
    condition = "input.density == true",
    sliderInput("bw_adjust", "Bandwidth adjustment:",
                min = 0.2, max = 4, value = 1, step = 0.2)
  )
)

server <- function(input, output, session) {
  output$main_plot <- renderPlot({
    x <- faithful$eruptions
    hist(x, probability = TRUE, breaks = as.numeric(input$n_breaks),
         xlab = "Duration (minutes)", main = "Geyser eruption duration")
    if (input$individual_obs) rug(x)
    if (input$density) {
      lines(density(x, adjust = input$bw_adjust), col = "blue", lwd = 2)
    }
  })
}

shinyApp(ui, server)
