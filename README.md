# Population-vector decoding

**Population-vector decoding of reach direction in M1**

**English** · [한국어](README.ko.md)

> A Julia study project that **guesses which way a monkey moved its arm using only the activity of motor-cortex neurons**.

## 1. Introduction

A starting question for brain–computer interfaces is whether movement can be read out from neural activity. Georgopoulos et al. (1982, 1986) showed that each neuron has a preferred direction, and that summing the "votes" of many neurons reveals the direction of the arm movement: the population vector.

## 2. Goal

Implement this classic method myself on public monkey motor-cortex (M1) data (Flint et al., 2012) and see how a neural population carries movement direction.

## 3. Implementation

1. **Find events**: target onset and movement onset/end from hand velocity.
2. **Find each neuron's preferred direction**: fit a cosine curve to the mean firing rate per direction.
3. **Decode with the population vector**: well-tuned neurons vote along their preferred direction; the sum estimates the movement direction.
4. **Cross-validate**: decode only trials not used for fitting, and compare with randomly shuffled direction labels.
5. **Look over time**: slide a short window to see when the population vector starts pointing toward the target.

## 4. Results

![Population vectors built from unit contributions](outputs/population_vector/pv_direction_mean_tet.gif)

*Thin lines are each neuron's "vote", the blue arrow is their sum (the population vector), and grey is the actual arm movement.*

- Many M1 neurons showed cosine-shaped direction preferences, spread around the circle.
- Their votes alone recovered the movement direction on unseen trials far better than chance.
- The population began pointing toward the upcoming direction **about 0.1 s before the hand moved**.

![Population vector over time](outputs/time_resolved/pv_time_resolved.gif)

*Population vectors computed in a window sliding around movement onset. The arrows grow toward the target before the hand starts to move.*

## 5. Discussion

Reproducing the core result of a 40-year-old study with public data and my own code made it concrete that **information is shared across a population of neurons**, not held by a single cell. That direction information appears before movement shows the activity reflects planning, not just a response.

There were clear limits. Few tuned neurons preferred 225°–315°, so the vectors for the 270° and 315° targets leaned toward their neighbors. This taught me that the population vector **relies on preferred directions being spread evenly**, and led me to the optimal linear estimator (Salinas & Abbott, 1994), which corrects for it. I also used a single session, so I have not yet checked whether the result holds across sessions. Next, I would like to try the optimal linear estimator and latent-state decoding.

<details>
<summary>How to run</summary>

Download `Flint_2012_e1.mat` from [CRCNS DREAM](https://crcns.org/data-sets/movements/dream) into `data/`, then (Julia 1.10+):

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. scripts/01_single_unit_tuning.jl
julia --project=. scripts/02_population_vector.jl data/Flint_2012_e1.mat tet
julia --project=. scripts/03_time_resolved_pv.jl
```

Figures are written to `outputs/`.
</details>

## References

- Georgopoulos et al. (1982). *J. Neurosci.*, 2(11), 1527–1537. · Georgopoulos et al. (1986). *Science*, 233, 1416–1419.
- Flint et al. (2012). *J. Neural Eng.*, 9(4), 046006. · Walker & Kording (2013). *PLoS ONE*, 8(11), e78747.
- Salinas & Abbott (1994). *J. Comput. Neurosci.*, 1(1–2), 89–107.

Junho Heo, Brain–AI Interface Lab, Baekseok University
