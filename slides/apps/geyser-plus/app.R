# Old Faithful explorer with two extensions (Lecture 17, group activity)
# Run with: shiny::runApp("slides/apps/geyser-plus")
library(shiny)

ui <- fluidPage(
  titlePanel("Old Faithful explorer"),
  selectInput("variable", "Variable:", choices = names(faithful)),    # new
  selectInput("n_breaks", "Number of bins (approximate):",
              choices = c(10, 20, 35, 50), selected = 20),
  checkboxInput("individual_obs", "Show individual observations"),
  checkboxInput("density", "Show density estimate"),
  plotOutput("main_plot", height = "300px"),
  textOutput("summary"),                                              # new
  conditionalPanel(
    condition = "input.density == true",
    sliderInput("bw_adjust", "Bandwidth adjustment:",
                min = 0.2, max = 4, value = 1, step = 0.2)
  )
)

server <- function(input, output, session) {
  x <- reactive(faithful[[input$variable]])                           # new
  output$main_plot <- renderPlot({
    hist(x(), probability = TRUE, breaks = as.numeric(input$n_breaks),
         xlab = "minutes", main = input$variable)
    if (input$individual_obs) rug(x())
    if (input$density) {
      lines(density(x(), adjust = input$bw_adjust), col = "blue", lwd = 2)
    }
  })
  output$summary <- renderText({                                      # new
    sprintf("n = %d, mean = %.2f, sd = %.2f", length(x()), mean(x()), sd(x()))
  })
}

shinyApp(ui, server)
