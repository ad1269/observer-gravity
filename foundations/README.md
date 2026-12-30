# Program map

| Level | Objective | Current boundary |
|---|---|---|
| 1 | Distinguishability and interference | Projector chords induce a path metric on a chosen state family. Physical placement is an input. |
| 2 | Recoverability and interventions | Records constrain channels. Endpoint success can hide intermediate corruption. |
| 3 | Time and symplectic structure | Clocks, noncommuting operations and canonical pairs in restricted systems. No preferred factorization derived. |
| 4 | Common causal cone | Conditional transport and characteristic tests. Reversibility alone fails. |
| 5A | Focusing | Local affine and small-ball identities need a calibrated geometry and source. |
| 5B | Dynamics | Restricted Hamiltonian uniqueness requires strong closure. |
| 5C | Interacting observers | Active. Explain which combinations of energy and gravitational data are admissible. |
| 6 | Matter and gravity | Require interactions, stability and a continuum limit. |
| 7 | Constants and initial conditions | No selection theorem. |

## Dependency graph

Solid links organize conditional work. Dashed links require new results.

```mermaid
flowchart TD
  A["Records and operations"] --> B["Energy ambiguity T01"]
  A --> C["Phase reconstruction T04"]
  C -.-> D["Operational metric"]
  B -.-> E["Physical energy constraint"]
  D --> F["Curvature estimator T05"]
  E -.-> G["Common response"]
  F -.-> G
  H["Null boundary charges"] -.-> E
  I["Clock operations"] -.-> J["Deformation algebra"]
  J --> K["Conditional Ward analysis T06"]
  K -.-> G
```

## Search protocol

Vary state space, admissible operations, factorization, constraints, reference state, dynamics, regulator and measurement map separately. Define equivalence up to gauge before counting models. Record which alternatives survive removal of each premise. Reversibility of the global evolution need not give an observer a reversible channel.
