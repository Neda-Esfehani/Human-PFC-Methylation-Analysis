#!/usr/bin/env Rscript

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
source(file.path(script_dir, "lib", "gtm_utils.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

config_path <- parse_config_argument("Plot the final GTM ELBO convergence trace")
config <- read_pipeline_config(config_path)
input_dir <- result_path(config, "02_training", "final_model")
output_dir <- ensure_dir(result_path(config, "figures", "02_training"))
trace <- fread(file.path(input_dir, "convergence_trace.tsv"))

initial_elbo <- trace[which.min(iteration), elbo]
final_elbo <- trace[which.max(iteration), elbo]
total_gain <- final_elbo - initial_elbo
last_iteration <- max(trace$iteration)

p_elbo <- ggplot(trace, aes(iteration, elbo)) +
  geom_line(linewidth = 0.9, color = "#2A6F97") +
  geom_point(
    data = trace[iteration %% 5L == 0L],
    size = 1.5, color = "#2A6F97"
  ) +
  geom_point(
    data = trace[which.max(iteration)],
    size = 2.8, color = "#C44536"
  ) +
  labs(
    x = NULL,
    y = "Evidence lower bound (ELBO)"
  ) +
  theme_classic(base_size = 10)

delta_trace <- trace[
  is.finite(absolute_delta_elbo) & absolute_delta_elbo > 0
]
p_delta <- ggplot(delta_trace, aes(iteration, absolute_delta_elbo)) +
  geom_line(linewidth = 0.8, color = "#6A4C93") +
  geom_point(size = 1.1, color = "#6A4C93") +
  scale_y_log10() +
  labs(
    x = "GTM iteration",
    y = expression("|Delta ELBO|")
  ) +
  theme_classic(base_size = 10)

figure <- p_elbo / p_delta +
  plot_annotation(
    title = "Final GTM training convergence",
    subtitle = sprintf(
      "ELBO %.5f to %.5f (gain %.5f); final recorded iteration %d",
      initial_elbo, final_elbo, total_gain, last_iteration
    ),
    theme = theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 10)
    )
  )

ggsave(
  file.path(output_dir, "final_model_elbo_convergence.pdf"),
  figure, width = 8, height = 7
)
ggsave(
  file.path(output_dir, "final_model_elbo_convergence.png"),
  figure, width = 8, height = 7, dpi = 320, bg = "white"
)

