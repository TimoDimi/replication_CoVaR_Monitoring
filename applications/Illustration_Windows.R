library(tidyverse)
library(ggplot2)
library(dplyr)

# Parameters ----
n <- 51   # total number of days
m <- 11    # monitoring window length

# Create data ----
# Each window goes from start=i to end=i+m-1
windows <- data.frame(
  window_id = c(7,6,2,1),
  start = c(1,2,(n - m), (n - m + 1)),
  end = c(m, m+1, n-1,n)
  # start = 1:(n - m + 1),
  # end = m:(n)
)

# Expand to one row per day per window
timeline <- windows %>%
  rowwise() %>%
  mutate(days = list(start:end)) %>%
  unnest(cols = days)


ggplot(timeline, aes(x = days, y = window_id)) +
  geom_tile(aes(width = 0.9, height = 0.8), fill = "blue", color = "blue") +
  geom_point(data=tibble(x=c(18,25,33), y=c(5,4,3)), aes(x=x, y=y), col="blue", size=2) +
  scale_x_continuous(breaks = seq(1,n,by=10),
                     labels = c(
                       "1",
                       expression(italic(m)),
                       "",
                       "",
                       expression(italic(n - m + 1)),
                       expression(italic(n))
                     )) +
  scale_y_continuous(breaks = 1:(n - m + 1)) +
  labs(
    x = "Day",
    y = "Window ID (numeric)"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.title.y = element_blank(),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank()
  ) 


ggsave("applications/plots/Illustration_Windows.pdf", width=8, height=1.8)



# Plot ----
# ggplot(timeline, aes(x = days, y = factor(window_id))) +
#   geom_line(col="red", linewidth=2) +
#   scale_x_continuous(breaks = seq(0,n,by=10)) +
#   labs(
#     x = "Day",
#     y = ""
#   ) +
#   theme_minimal(base_size = 14) +
#   theme(
#     axis.title.y = element_blank(),
#     axis.text.y  = element_blank(),
#     axis.ticks.y = element_blank(),
#     panel.grid.major.y = element_blank(),
#     panel.grid.minor.y = element_blank()
#   ) 