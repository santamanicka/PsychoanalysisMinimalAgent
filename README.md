# 'Psychoanalysis' of a Minimal Agent

Source code for the paper:

> **S. Manicka and I. Harvey**, "'Psychoanalysis' of a Minimal Agent,"
> *Artificial Life XI: Proceedings of the Eleventh International Conference on the Simulation and Synthesis of Living Systems*, pp. 382-389, MIT Press, 2008.

Center for Computational Neurosciences and Robotics,
School of Cognitive and Computing Sciences,
University of Sussex, Brighton BN1 9QH, United Kingdom

## Overview

This project uses evolutionary robotics techniques to evolve Continuous Time Recurrent Neural Networks (CTRNNs) that solve the **Secretary Problem** (also known as the Dowry Problem) -- a classic problem in optimal stopping theory that requires memory and judgment.

A sequence of values drawn from an unknown range is presented to the agent one at a time. The agent must decide to accept or reject each value as it appears, with the goal of maximizing the rank of the chosen value. The provably optimal strategy is to reject the first ~37% of candidates and then choose the next one that is the best seen so far.

The key findings are:

1. A 4-neuron CTRNN evolved a strategy strikingly similar to the analytically optimal strategy
2. Two networks with nearly equal fitness values evolved significantly different strategies
3. Behavioral analysis of neuronal activation levels ("psychoanalysis") revealed interpretable decision-making patterns including aspiration-setting and cautious evaluation

## Architecture

The CTRNN uses 4 fully-connected neurons with the following dynamics:

```
tau_i * dy_i/dt = -y_i + sum_j(w_ji * z_j) + g * I_i

z_j = 1 / (1 + exp(-(y_j + beta_j)))
```

where:
- `y_i` = cell potential of neuron i
- `tau_i` = time constant (decay constant)
- `w_ji` = connection weight from neuron j to neuron i
- `z_j` = firing rate (sigmoidal output) of neuron j
- `beta_j` = bias of neuron j
- `g` = sensory gain factor
- `I_i` = external input (binary, fed to node 1 only)

### Experimental Setup

- **Trials**: 60 trials per simulation, each with 20 unique items
- **Item presentation**: External input held at 1 for `value / timestep` iterations (timestep = 0.2)
- **Inter-item gap**: Input cleared for 2 simulated seconds (10 steps) between items
- **Decision**: When the output neuron (node 4) activation exceeds 0.5, the current item is accepted
- **Fitness**: Mean relative rank of chosen items (normalized to [0, 1])

### Evolved Networks

**Network N1** (mean rank choice = 0.79):

| | i=1 | i=2 | i=3 | i=4 |
|---|---------|---------|---------|---------|
| j=1 | -2.853552 | -2.087797 | 0.612068 | 2.975119 |
| j=2 | -0.585138 | 3.029250 | -1.806782 | 0.330331 |
| j=3 | -3.342187 | 1.828053 | 1.184740 | -4.909308 |
| j=4 | 0.125955 | 0.641515 | -1.510127 | -1.685360 |

tau = [3.563501, 46.563980, 0.327475, 39.911218], beta = [0.898813, -0.569968, -0.122038, -0.734500], gain = 3.352800

**Network N2** (mean rank choice = 0.75):

| | i=1 | i=2 | i=3 | i=4 |
|---|---------|---------|---------|---------|
| j=1 | -0.744026 | 2.395746 | -0.296505 | 2.120096 |
| j=2 | 0.818743 | -4.829388 | -3.410042 | -3.145099 |
| j=3 | -0.344417 | 1.448848 | 4.833700 | 4.198339 |
| j=4 | -4.913282 | 1.830852 | -0.096895 | 1.296698 |

tau = [3.939339, 358.841803, 17.613176, 22.553297], beta = [-1.336118, 0.079064, -1.928700, -1.408360], gain = 4.167492

## Repository Structure

```
src/
  dowry_evolve.cpp           # GA evolution of CTRNNs for the Secretary Problem
  dowry_simulate.cpp         # Simulation and analysis with evolved networks
  dowry_variants.cpp         # Variant experiments with different thresholds
  dowry_experiment.cpp       # Extended experiment with activation logging
  dowry_sequence.cpp         # Sequential presentation analysis
  dowry_threshold.cpp        # Threshold sensitivity experiments
  evolve_problem_sequence.cpp # Evolution with optimized problem sequences
  relative_rank.cpp          # Relative rank computation utility
  trial_rank.cpp             # Trial ranking utility
  ctrnn_template.cpp         # Base CTRNN template (adapted from Eduardo's code)

matlab/
  NEURON1.M ... NEURON5.M    # Per-neuron activation analysis plots
  GRAPH2.M, GRAPH4.M         # Performance visualization
  FULLRAND.M                 # Full randomized trial analysis
  DRAWFIGU.M                 # Figure drawing utilities (not present, see DOWRYSIM.M)

data/
  weight_values.mat          # Evolved weight matrices (MATLAB v5 format)
  bias_values.mat            # Evolved bias values (MATLAB v5 format)
  parameters.txt             # Parameter sweep records
  findings.txt               # Experimental findings and observations
  dowry_progress.txt         # Development progress notes
```

## Building and Running

### Evolution (evolve new networks)

```bash
cd src
g++ dowry_evolve.cpp -lm -O3 -o dowry_evolve
./dowry_evolve
# Outputs: dowryFitN3.dat (fitness per generation)
```

### Simulation (replay evolved networks)

```bash
cd src
g++ dowry_simulate.cpp -lm -O3 -o dowry_simulate
./dowry_simulate
# Outputs: dowanals1B.dat (trial-by-trial analysis)
```

The network parameters are hardcoded in `dowry_simulate.cpp`. Uncomment the desired network block (N1 or N2) to select which evolved network to simulate.

### Analysis (MATLAB)

The MATLAB scripts load `.dat` output files and plot activation levels, performance metrics, and behavioral analyses.

## Evolution Parameters

- **Algorithm**: Microbial GA (Inman Harvey's variant) with explicit elitism
- **Population**: 50 individuals
- **Generations**: 5,000-25,000
- **Genome**: 25 real-valued genes (16 weights + 4 taus + 4 biases + 1 gain)
- **Mutation**: Uniform random, probability 0.2-0.3, range +/-0.3
- **Recombination**: Probability 0.2
- **Elitism**: Top 5-8% selected for tournaments
- **Tau mapping**: `tau = 10^(gene * 2.8 - 1)`, range [10^-1, 10^1.8]
- **Weight mapping**: `w = gene * 10 - 5`, range [-5, 5]
- **Bias mapping**: `b = gene * 3 - 1.5`, range [-1.5, 1.5]
- **Gain mapping**: `g = gene * 6 + 1`, range [1, 7]

## References

- Beer, R. D. (1996). Toward the evolution of dynamical neural networks for minimally cognitive behavior. *From Animals to Animates IV*, pp. 421-429.
- Tuci, E., Harvey, I., and Todd, P. M. (2002). Using a net to catch a mate: Evolving CTRNNs for the Secretary problem. *SAB 2002*.
- Harvey, I., Di Paolo, E., Wood, R., Quinn, M., and Tuci, E. A. (2005). Evolutionary Robotics: A new scientific tool for studying cognition. *Artificial Life*, 11(1-2), pp. 79-98.
- Ferguson, T. S. (1989). Who solved the secretary problem? *Statistical Science*, 4(3), pp. 282-296.

## License

This code was developed as part of an MSc research project at the University of Sussex (2007-2008).
