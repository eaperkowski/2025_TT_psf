perc_atom <- function(starting = 420, ending = NA) {
  
  delta_ppm = ending - starting
  
  perc_atom = ((starting * 0.011) + (delta_ppm * 0.99)) / (starting + delta_ppm)
  
  return(perc_atom)
}

# Chamber 1
perc_atom(ending = 833)

# Chamber 2
perc_atom(ending = 715)

# Chamber 3
perc_atom(ending = 762)

# Chamber 4
perc_atom(ending = 764)

# Chamber 5
perc_atom(ending = 673)
