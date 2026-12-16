# Rendezvous communication

Two parallel applications can partition the same physical region in different
ways. To exchange data in the overlap, the applications use a common
rendezvous partition. Each application can determine which rendezvous cell
contains a point or mesh entity using its own geometry information.

```{figure} figures/rendezvous-partition.png
:alt: Two LTX meshes colored by different application partitions, with the same black rendezvous grid over both.

Figure 7 of the PCMS paper. The unstructured mesh on the left is graph
partitioned. The field-following mesh on the right is partitioned by
geometric classification. The black grid is the rendezvous partition.
```

Follow one black cell in the figure. Each application sends the data it owns
in that cell to the corresponding rendezvous rank. Data from multiple ranks
and from both applications can meet there. The rendezvous partition needs to
be compact and make partition membership cheap to compute. The structured
grid in the figure is one choice.

Section 4 of the [PCMS paper](https://doi.org/10.1016/j.cpc.2026.110283)
describes the algorithm and its implementation using redev and ADIOS2.
