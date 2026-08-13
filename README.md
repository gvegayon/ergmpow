

# ergmpow: Power calculation in Exponential-Family Random Graph Models

## Overview

The `ergmpow` package provides functions to assist researchers in power
calculations for ERG models. With `ergmpow`, users can estimate (a) the
required number of networks for a multilevel ERG model, (b) the number
of networks for egocentric models, (c) the number of nodes for snowball
sampling, and (d) the number of time points for TERGM and STERGM models.

## Description

### Simulation-based power calculation (pre-trained ML models)

Using a pre-trained ML model, users can estimate the required sample
size for a range of ERG models. To create such a model, we used the
following approach:

1.  **Simulate**: Generate a large number of networks with varying
    parameters (e.g., number of nodes, density, etc.).
2.  **Estimate**: Fit the ERG model to each network and compute coverage
    (true/false) for each parameter in each model.
3.  **Predict**: Train a machine learning model that predicts empirical
    power as a function of an expected density, number of nodes, effect
    size, and power:

``` math
n = f(density, nodes, effect size, power)
```

The next section describes the process

### Describing the network

A key aspect of power calculation is that we still need to some prior
information about the networks we are sampling from. Two fundamental
pieces of information the user must provide are a prior for the node
count and a prior for the density of the network. The density component
is particularly important since we use it to compute conditional ERGMs:
given the density is highly colinear with most ERG terms, this provides
a strong prior for the model as a whole. We use the `pow_net_prior()`
function:

``` r
# Loading the package
library(ergmpow)

# Describing the network:
# This serves as a prior for the model
net_desc <- pow_net_prior(
  # Required parameters
  size           ~ uniform(20, 100),
  density        ~ uniform(0.05, 0.2),
  # Additional parameters
  node('gender') ~ binomial(n = 2, p = 0.5),
  node('age')    ~ normal(mean = 30, sd = 5)
)
```

Each included equation will be used by the power calculation function to
integrate over the prior distribution of networks. In practice, the
`pow_net_prior()` generates samples of baseline networks that then are
reduced through embeddings to be feed to the ML algorithm. With the
prior defined, we can then use the power calculation function:

``` r
required_sample_size <- pow_calc(
  # The design
  net_desc ~
    # Actual effect sizes
    2 * mutual + 
    1 * nodematch('gender'),
  # The desired power
  pow = c(0.8, 0.9)
)
```

The power calculation algorithm follows:

1.  **Networks (graph embeddings)**: Using the `net_desc` prior, we
    generate a large number of networks with the specified
    characteristics (e.g., size, density, node attributes). The data is
    then collapsed into a lower-dimmensional representation using a
    graph embedding algorithm. The idea is that we can represent the
    distribution of networks into a single vector that can be used as
    input to the ML model. In terms of the data dimensions, we can think
    of this as:

    ``` math
    \text{Embedding}(\left\{n^2_i\right\}_{i=1}^{\text{n networks}})\to\\%
    \text{Pooling}(\left\{n_i\times D\right\}_{i=1}^{\text{n networks}})\to\\%
    \text{Embedding}(\text{n networks}\times D)\to%
     (1 \times E_g)
    ```

    In this process, the first embedding and pooling operations (e.g.,
    min, max, mean, etc.) reduces the dimension of each network to
    $1 \times D$, leading an array of size $\text{n networks}\times D$.
    The second embedding then reduces the dimension of the entire set to
    a single vector of $1 \times E_g$.

2.  **Sufficient statistics embeddings (transformer)**: For each
    network, we compute a large array of sufficient statistics,
    including those specified in the model formula, and then collapse
    these into a lower-dimensional representation using
    transformer-based embeddings. Similar to the previous process, this
    would be something like:

    ``` math
    \text{Embedding}(\text{n networks}\times E_s)\to%
    (1 \times E_s)
    ```

    This embedding can leverage transformer-based architectures to learn
    a representation of the sufficient statistics that is useful for
    predicting power.

3.  **Build the model**: We use the following architecture

``` mermaid
flowchart TB
  model[ML Model]

  subgraph Proc[Prior distribution]
    G((Networks))-->|Generate embeddings|E_nets[Network<br>Embedding]
    G-->|Compute sufficient statistics|E_stats[Sufficient<br>Statistics]
  end

  E_nets-->|Input| model
  E_stats-->|Input| model

  subgraph Config[Desired power]
    pow((Power))
    esize((Effect<br>size))
  end

  Config-->|Input| model
  
  model -->|Generates| sample_size[Required<br>sample size]
```
