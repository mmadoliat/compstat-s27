# compstat-s27

Course webpage for MATH 4750 / MSSC 5750 - Computational Statistics, Marquette University, Spring 2027  
Site: https://mmadoliat.github.io/compstat-s27/

## Structure
- `_quarto.yml` - website configuration (style follows RegAna-f26 and scicomp-s27)
- `index.qmd` - schedule, read from the Google Sheet "MATH 4750 - Spring 2027 - Schedule" each time the site is built
- `prep.qmd` - weekly preparation: readings and questions for the Tuesday quizzes
- `slides/` - Quarto revealjs decks, one per lecture (`NN-topic.qmd`; `00` is a probability review for self-study, `99` a supplement)
  - `slides/slides.scss` - house theme, plus the activity, checkpoint, package, preparation, and MSSC 5750 boxes
  - `slides/R/stepper.R`, `slides/stepper.html` - step-by-step animations and the activity timer
  - `slides/data/` - data used by the decks; `slides/apps/` - Shiny apps, for example `shiny::runApp("slides/apps/geyser")`
- `code/` - R code of each deck (extracted with `code/purl.R`)
- `python/` - optional Python version of each lecture
- `hw/` - homework assignments (no solutions are posted in this repository)
- `project-description.qmd` - project guidelines
- `_freeze/` - cached execution results, so GitHub Actions does not re-run the decks

The companion R package is on the `main` branch of https://github.com/mmadoliat/CompStat/tree/main

## Animations
Any chunk that draws several plots becomes an animation with play, pause, and step buttons:

````
```{r}
#| label: my-anim
#| opts.label: anim
#| interval: 1.5
#| fig-asp: 0.45
for (s in steps) draw(s)     # one plot = one frame
```
````

## Rendering
```r
renv::restore()              # once
renv::install(c("mmadoliat/CompStat@main", "ash", "cluster", "energy", "fastICA", "fda", "glmnet",
                "Lahman", "lobstr", "microbenchmark", "mvtnorm", "png", "protoclust", "roxygen2", "sloop"))
```
The packages in the second call are used by single decks; you need them only when you re-render these decks. The results of the Keras models in Lectures 28 and 29 are stored in `slides/data/`, so TensorFlow is not needed to render.

Then `quarto render` (or Render in RStudio/Positron), commit, and push. GitHub Actions publishes the site to the `gh-pages` branch.
After changing a deck, update its R script with `Rscript code/purl.R`.
