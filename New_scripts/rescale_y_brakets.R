library(dplyr)

### Write a function to equalize y values across groups 
rescale_bracket_y <- function(stat_df, group_col, start_y, step_y) {
  stat_df %>%
    # Group dynamically by the string name of your grouping column
    group_by(.data[[group_col]]) %>%
    # Optional: sort by bracket width so shorter brackets sit below wider ones
    arrange(abs(xmax - xmin), .by_group = TRUE) %>%
    mutate(
      y.position = start_y + (row_number() - 1) * step_y
    ) %>%
    ungroup()
}
