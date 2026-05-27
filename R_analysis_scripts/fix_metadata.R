# fix metadata names
library(dplyr)
fix_metadata <- function(metadata) {
  metadata <- metadata |> mutate(Treatment = case_match(Treatment, "Narasin / Virginiamycin" ~ "Virginiamycin", "Narasin / Bambermycin" ~ "Bambermycin", "Narasin / Oxytetracycline Low" ~ "Oxytet_Low", "Narasin / Oxytetracycline High" ~ "Oxytet_High","Control" ~ "Control", "Narasin / Bacitracin" ~ "Bacitracin", "Narasin" ~ "Narasin"))
  metadata <- metadata |> mutate(Flock_txt = case_match(Flock_txt, "Flock_1" ~ "Flock 1", "Flock_2" ~ "Flock 2", "Flock_3" ~ "Flock 3"))
  return(metadata)
}
