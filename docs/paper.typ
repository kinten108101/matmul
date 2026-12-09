#import "strassen stuff/strassen.typ"
#import "evaluation/evaluation.typ"
= Background: analysis of parallel algorithms
= Contributions
#include "contribution.typ"
= Methodology
== Constraints
#include "constraints.typ"
== Core: Simple matrix multiplication
#include "core stuff/core.typ"
== Strassen: Dynamic programming
#strassen.basic
== Algorithmic parallelization
=== Parallelizing Core
=== Parallelizing Strassen
#strassen.openmp
== Distributed-memory concurrency
=== Distributing Core
=== Distributing Strassen
#strassen.openmpi
= Evaluation
== Methodology
#evaluation.methodology
== Results
#evaluation.strassen
= Related works: advanced techniques
#include "ideas.typ"
= Conclusion
= Acknowledgement
#bibliography("works.yml")
// vi: set nowrap:
