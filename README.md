# CoarseGraining

Code accompanying the preprint:

> "Scaling signatures of near-critical dynamics in large-scale electrophysiology of resting human brain"
> [arXiv](https://arxiv.org/pdf/2602.17820)
>
> ## Abstract
> Scaling laws are a hallmark of systems poised near criticality and have been reported in populations of spiking neurons. Whether similar scaling principles govern large-scale human brain activity and how they relate to underlying neural physiology
> remain unresolved. Here, we analyze large-scale electrophysiological recordings of human resting-state brain activity and apply a renormalization-group-inspired coarse-graining to track collective neural dynamics across spatial scales. We find that
> multiple observables exhibit robust scale-invariant behavior: with increasing coarse-graning, activity variance and correlations grow  according to power laws, covariance eigenspectra follow a unique  scaling law, and neuronal avalanche statistics
> remain unchanged. Using an analytically tractable recurrent network model, we show that the observed scaling signatures arise close, but slightly below criticality, and that the scaling exponents can be modulated by network inhibitory drives. These
> findings demonstrate that renormalization-style scaling analysis can uncover signatures of critical dynamics in non-invasive human electrophysiology and suggest a principled route toward estimating excitation–inhibition balance from large-scale
> brain recordings.

This repository contains Python scripts implementing the coarse-graining procedure introduced by Meshulam et al. in 
*"Coarse Graining, Fixed Points, and Scaling in a Large Population of Neurons"*, as used in the paper.

## Files

- `cg_funcs.py`: Coarse-graining steps, cluster tracking, within-cluster covariance eigenspectra
- `analyse_quantities.py` include functions for computing silence probability, cluster variance, and autocorrelation properties of coarse-grained variables across renormalization steps.

## Model
The code for the adaptive Ising network model is in a separate repository: https://github.com/demartid/stat_mod_ada_nn

## Requirements

Python 3 with standard scientific libraries:

- numpy
- scipy
- matplotlib

## Citation

If you use this code, please cite the paper and the archived code:

```bibtex
@article{topal2026scaling,
  title   = {Scaling signatures of near-critical dynamics in large-scale electrophysiology of resting human brain},
  author  = {Topal, Irem and Poggialini, Anna and Dal Maschio, Marco and De Martino, Daniele and Shriki, Oren and Lombardi, Fabrizio},
  journal = {Communications Biology},
  year    = {2026},
  doi     = {to be added}
}

@software{topal2026coarsegraining,
  author = {Topal, Irem},
  title  = {CoarseGraining},
  year   = {2026},
  doi    = {to be added},
  url    = {https://github.com/lffrrnt/CoarseGraining}
}
```

## License

This project is licensed under the MIT License.
