

# ergmpow: Power calculation in Exponential-Family Random Graph Models

## Overview

The `ergmpow` package provides functions to assist researchers in power
calculations for ERG models. With `ergmpow`, users can estimate (a) the
required number of networks for a multilevel ERG model, (b) the number
of networks for egocentric models, (c) the number of nodes for snowball
sampling, and (d) the number of time points for TERGM and STERGM models.

## Usage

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

## ML architecture

1.  **Networks (graph embeddings)**: Using the `net_desc` prior, we
    generate a large number of networks with the specified
    characteristics (e.g., size, density, node attributes). The data is
    then collapsed into a lower-dimmensional representation using a
    graph embedding algorithm. The idea is that we can represent the
    distribution of networks into a single vector that can be used as
    input to the ML model. In terms of the data dimensions, we can think
    of this as:

``` math
\begin{aligned}
\text{Embedding}(\left\{n^2_i\right\}_{i=1}^{\text{n networks}})&\to\\
\text{Pooling}(\left\{n_i\times D\right\}_{i=1}^{\text{n networks}})&\to\\
\text{Embedding}(\text{n networks}\times D)&\to (1 \times E_g)
\end{aligned}
```

In this process, the first embedding and pooling operations (e.g., min,
max, mean, etc.) reduces the dimension of each network to $1 \times D$,
leading an array of size $\text{n networks}\times D$. The second
embedding then reduces the dimension of the entire set to a single
vector of $1 \times E_g$.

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

This embedding can leverage transformer-based architectures to learn a
representation of the sufficient statistics that is useful for
predicting power.

3.  **Padding**: The pre-trained model supports a wide range of model
    specifications. To ensure that the input to the model is consistent,
    we pad the input with zeros for any missing terms. This is a common
    practice in machine learning to ensure that the input dimensions are
    consistent across different samples.

The final process can be summarized in the following diagram:

``` mermaid
flowchart TB
  model[ML Model]

  subgraph Proc[Prior distribution]
    G((Networks))-->|Generate<br>embeddings|E_nets[Network<br>Embedding]
    G-->|Compute<br>sufficient statistics|S_stats[Sufficient<br>Statistics]
    S_stats-->|Generate<br>embeddings|E_stats[Sufficient<br>Statistics<br>Embedding]
  end

  E_nets-->|Input| model
  E_stats-->|Input| model

  subgraph Config[Desired power]
    pow((Power))
    spects((Model<br>specification))
    esize((Effect<br>size))
  end

  Config-->|Padding| Config_padded[Padded data]

  Config_padded-->|Input| model
  
  model -->|Generates| sample_size[Required<br>sample size]
```

## Roadmap: a model that does not depend on a fixed set of terms

The architecture above pads every specification to a fixed dictionary of
terms (step 3 of the architecture). The cost is that adding an ERGM term
changes the input layout and invalidates a trained model. The current
implementation works this way.

The intended direction is to describe a model as a *set of terms*, each
a row of a table, rather than as slots in a fixed vector:

- Each term contributes one row: its effect size $\theta_k$, its
  parameters (such as the `gwesp` decay or the $k$ of `kstar(k)`) as
  columns, and a **descriptor** of what the statistic does under the
  prior.
- A shared encoder maps every row to an embedding, and a set encoder
  (transformer or DeepSets layer) pools the rows into one model
  embedding. Order does not matter and the number of terms can vary, so
  “padding” reduces to having fewer rows.
- The power head runs per term, so every term in the specification gets
  its own prediction.
- Descriptors are computed by simulating networks from the prior and
  recording the behaviour of each statistic, e.g. its mean, variance,
  and correlation with the other statistics in the model. ERGM
  simulation is cheap, so this overhead is small, and it adapts the
  descriptor to the problem at hand.

This supports two ways of extending the set of terms:

1.  **Fine-tuning (first target).** To add a term, simulate training
    data for it and fine-tune the trained model. There is no slot limit
    and no retraining from scratch.
2.  **Zero-shot (the longer-term aim).** Predict power for a term that
    was *never* seen in training, from its descriptor alone. This was
    the original motivation for the approach, and it is the harder goal:
    it depends on descriptors that capture what makes a term easy or
    hard to detect, and it needs held-out *terms*, not only held-out
    configurations, to validate. It is not implemented yet.

## Training process

The training process of the described ML architecture can be
computationally burdensome. While what we describe here consists of the
ideal training process, the initial implementation holds a subset of the
full training process. Particularly, we only explore a subset of the
parameter space. The ultimate benefit of this procedure is that we only
need to simulate and train the ML algorithm once; subsequent power
calculations can be performed in a fraction of a second. The training
process consists of the following steps:

1.  **Parameter Sampling**. We sample a large number of model parameters
    that pertain to $K$ sufficient statistics, *e.g.*, `mutual`,
    `gwesp`, `gwdsp`, `nodefactor`, `nodematch`, and `absdiff`; denote
    this set as $\Theta \in \mathbb{R}^K$. The parameters are sampled
    from a uniform distribution over a wide range of values to ensure
    that the model is trained on a diverse set of networks. Furthermore,
    we can create combinations of parameters masking some terms to
    ensure that the model is trained on a wide range of scenarios. For
    instance:

``` math
\Theta \equiv \left[\begin{array}{lccccc}
  & \text{mutual} & \text{gwesp} & \text{gwdsp} & \text{nodefactor} \\
\theta_1 = & [.5 & .1 & .2 & -.1] \\
\theta_2 = & [.5 & .1 & \cdot & \cdot] \\
\theta_3 = & [.5 & \cdot & .2 & -.1] \\
\dots \\
\end{array}\right]
```

In this case, the first row represents a model with all terms included,
while the second and third rows represent models with some terms masked.
We then augment the set by sampling the number of networks and number of
nodes for each parameter set:

``` math
\text{S}_b \equiv \left\{\theta_b, n_b, \left\{N_b^i\right\}_{i=1}^{n_b}, d_b\right\}
```

Where $n_b \sim U(n_{min}, n_{max})$ and
$N_b^i \sim U(N_{min}, N_{max})$ are uniform distributions over the
number of networks and number of nodes, respectively, and
$d \sim U(0, 1)$ is the expected density. This ensures that the model is
trained on a wide range of network sizes and densities.

2.  **Estimate Power**. For each $S_b$, we simulate E experiments, where
    each consists of (a) sample $n_b$ network sizes, (b) generate $n_b$
    networks with the sampled parameters (conditional on the expected
    density $d_b$), and (c) fit a conditional ERG model to each network.
    We then compute the empirical power of the model by comparing the
    estimated parameters to the true parameters used to generate the
    networks:

``` math
\hat p(S_b) = \frac{1}{E}\sum_{e=1}^E \mathbb{I}\left(\theta_b \in \text{CI}(\hat\theta_b^E)\right)
```

Where $\text{CI}(\hat\theta_b^E)$ is the confidence interval for the
estimated parameters.

3.  **Characterize Potential Networks (feature engineering)**. Taking
    the observed sizes $N$ and estimated densities from the generated
    networks, we can generate random networks with similar
    characteristics, but uniformly distribured over the parameter space.
    Thus, we end up with the following set of features for each $S_b$:

``` math
\left\{%
\text{Graph Emb}(S_b), \text{Suff Stats Emb}(S_b), \theta_b, n_b, \hat p(S_b), d_b%
\right\}
```

This is the last step before training the ML algorithm.

4.  **Train the ML Algorithm**. The mapping can be described as follows:

``` math
\left\{%
\text{Graph Emb}(S_b), \text{Suff Stats Emb}(S_b), \theta_b, d_b, \hat p(S_b)%
\right\} \to n_b
```

Where the input features are the graph embeddings, sufficient statistics
embeddings, model parameters, expected density, and empirical power, and
the output is the required number of networks $n_b$ to achieve the
desired power. The ML algorithm is trained using a regression loss
function to minimize the difference between the predicted and true
values of $n_b$.

------------------------------------------------------------------------

Undoublty, of the four steps, step number 2 is the most computationally
intensive, which in principle may involve simulating millions of
networks and fitting thousands of ERG models.
