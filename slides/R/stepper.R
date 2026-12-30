# Step-by-step animations for the MATH 4750 decks -----------------------------
#
# Any chunk that draws several plots becomes a short animation with
# play / pause / step controls when it uses the "anim" options template:
#
#   ```{r}
#   #| label: greedy-anim
#   #| opts.label: anim
#   #| interval: 1.2              # seconds per frame when playing
#   for (s in steps) draw(s)      # one plot = one frame
#   ```
#
# The frames are ordinary knitr figures, so the animation is fully reproducible
# from the code in the deck. The player itself lives in slides/stepper.html.

hook_stepper <- function(x, options) {
  n     <- options$fig.num
  frame <- function(i) sub("-[0-9]+(\\.[a-z]+)$", sprintf("-%d\\1", i), x[1])
  alt   <- options$fig.alt
  if (is.null(alt)) alt <- paste("Animation frame for", options$label)
  imgs  <- vapply(seq_len(n), function(i) sprintf(
    '<img src="%s" class="stepper-frame%s" alt="%s (step %d of %d)">',
    frame(i), if (i == 1) " active" else "", htmltools::htmlEscape(alt[1], TRUE), i, n),
    character(1))
  width <- if (is.null(options$out.width)) "100%" else options$out.width
  paste0(
    sprintf('<div class="stepper" data-interval="%s" style="width:%s">\n',
            format(1000 * as.numeric(options$interval)), width),
    '<div class="stepper-frames">\n', paste(imgs, collapse = "\n"), "\n</div>\n",
    '<div class="stepper-bar">',
    '<button type="button" data-act="first" title="Restart">&#8634;</button>',
    '<button type="button" data-act="prev" title="Previous step">&#9664;</button>',
    '<button type="button" data-act="play" title="Play / pause">&#9654; Play</button>',
    '<button type="button" data-act="next" title="Next step">&#9654;</button>',
    sprintf('<input type="range" min="1" max="%d" value="1" aria-label="Step">', n),
    sprintf('<span class="stepper-count">1 / %d</span>', n),
    "</div>\n</div>")
}

knitr::opts_template$set(anim = list(
  fig.show = "animate", animation.hook = hook_stepper, interval = 1,
  echo = FALSE, fig.retina = 1, dpi = 110, dev = "png",
  fig.width = 13, fig.asp = 0.45, out.width = "88%"))
