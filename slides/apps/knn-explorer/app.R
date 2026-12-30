# k-NN regression explorer (Lecture 17, case study)
# Adapted from STAR-DS (Maadooliat, Choi, Cirkovic).
# Run with: shiny::runApp("slides/apps/knn-explorer")
library(shiny)
library(ggplot2)

# Computations: plain functions, tested without Shiny ------------------------

knn_pred <- function(train_x, train_y, test_x, k) {
  train_x <- scale(as.matrix(train_x))
  test_x <- scale(as.matrix(test_x), attr(train_x, "scaled:center"),
                  attr(train_x, "scaled:scale"))
  # column j holds the row numbers of the k nearest neighbors of test point j
  ids <- apply(test_x, 1, function(x0) {
    order(colSums((t(train_x) - x0)^2))[seq_len(k)]
  })
  ids <- matrix(ids, nrow = k)
  list(preds = colMeans(matrix(train_y[ids], nrow = k)), ids = ids)
}

make_split <- function(data, prop = 0.8) {
  idx <- sample(nrow(data), size = floor(prop * nrow(data)))
  list(train = data[idx, ], test = data[-idx, ])
}

mse <- function(obs, pred) mean((obs - pred)^2)
r2 <- function(obs, pred) 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
report <- function(name, obs, pred) {
  cat(sprintf("%s\n  MSE = %.2f   R2 = %.3f\n", name, mse(obs, pred), r2(obs, pred)))
}

# User interface -------------------------------------------------------------

ui <- fluidPage(
  titlePanel("k-NN Regression Explorer"),
  sidebarLayout(
    sidebarPanel(
      sliderInput("k", "Number of neighbors (k):", min = 1, max = 20, value = 5),
      actionButton("resample", "New train/test split"),
      hr(),
      h4("Performance"),
      verbatimTextOutput("trainPerf"),
      verbatimTextOutput("testPerf")
    ),
    mainPanel(plotOutput("predPlot", height = "400px"), tableOutput("predTable"))
  )
)

# Server ---------------------------------------------------------------------

server <- function(input, output, session) {
  vars <- c("wt", "qsec")
  split <- eventReactive(input$resample, make_split(mtcars), ignoreNULL = FALSE)
  fitted_vals <- reactive({
    tr <- split()$train
    knn_pred(tr[, vars], tr$mpg, tr[, vars], input$k)
  })
  predicted <- reactive({
    tr <- split()$train
    knn_pred(tr[, vars], tr$mpg, split()$test[, vars], input$k)
  })
  output$trainPerf <- renderPrint({
    report("Training set", split()$train$mpg, fitted_vals()$preds)
  })
  output$testPerf <- renderPrint({
    report("Test set", split()$test$mpg, predicted()$preds)
  })
  output$predPlot <- renderPlot({
    tr <- split()$train
    te <- split()$test
    ids <- as.vector(predicted()$ids)
    from <- rep(seq_len(nrow(te)), each = input$k)
    nn <- data.frame(x = te$wt[from], y = te$qsec[from],
                     xend = tr$wt[ids], yend = tr$qsec[ids])
    te$id <- seq_len(nrow(te))
    te$pred <- predicted()$preds
    ggplot() +
      geom_segment(aes(x, y, xend = xend, yend = yend), nn,
                   color = "grey50", linetype = "dotted") +
      geom_point(aes(wt, qsec, color = mpg), tr, size = 3) +
      geom_text(aes(wt, qsec, color = pred, label = id), te, size = 7,
                fontface = "bold") +
      scale_color_gradient(low = "#6A00A8", high = "#FCA636") +
      theme_classic(base_size = 16) + labs(x = "wt", y = "qsec")
  })
  output$predTable <- renderTable({
    te <- split()$test
    data.frame(id = seq_len(nrow(te)), car = rownames(te), actual = te$mpg,
               predicted = predicted()$preds)
  })
}

shinyApp(ui, server)
