#table()

#let methodology = [
  All Strassen parallel algorithms are calculated at a total of 16 threads/processors, performing a 1000x1000 matrix.
]

#let strassen = [
  #let nl = $
    \
    & #v(-1em) \
  $
  $
    #table(
      columns: 5,
      align: center,
      table.header[Matrix size][Sequential][OpenMP][MPI][Hybrid],
      [1000], [12.930287], [1.605570], [1.203992], [1.558353],
    )
  $
]
