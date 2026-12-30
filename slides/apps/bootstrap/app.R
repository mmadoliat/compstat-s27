# Bootstrap explorer: a button starts the computation (Lecture 17)
# Run with: shiny::runApp("slides/apps/bootstrap")
library(shiny)

minutes <- c(5, 8, 10, 14, 20, 45)       # commute times from Lecture 16
stats <- list(mean = mean, median = median, sd = sd)

ui <- fluidPage(
  titlePanel("Bootstrap explorer"),
  sidebarLayout(
    sidebarPanel(
      selectInput("stat", "Statistic:", choices = names(stats)),
      sliderInput("B", "Replicates B:", min = 100, max = 5000, value = 1000,
                  step = 100),
      actionButton("go", "Resample")
    ),
    mainPanel(plotOutput("hist"), textOutput("se"))
  )
)

server <- function(input, output, session) {
  reps <- eventReactive(input$go, {
    replicate(input$B, stats[[input$stat]](sample(minutes, replace = TRUE)))
  }, ignoreNULL = FALSE)                 # also run once at the start
  output$hist <- renderPlot({
    hist(reps(), breaks = 30, col = "#A7D5E8", border = "white",
         main = "Bootstrap replicates", xlab = "")
  })
  output$se <- renderText({
    sprintf("B = %d, standard error = %.2f", length(reps()), sd(reps()))
  })
}

shinyApp(ui, server)
