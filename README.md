# SVD-Based MIMO Channel Capacity Analysis

## Project Overview

This project investigates the application of Singular Value Decomposition (SVD) in Multiple-Input Multiple-Output (MIMO) wireless communication systems.

The objective is to understand how channel matrix properties, singular values, channel rank, and spatial multiplexing influence the achievable channel capacity.

The project combines linear algebra, digital signal processing, information theory, and numerical simulations.

## Project Objectives

- Apply Singular Value Decomposition to MIMO channel matrices.
- Analyze singular-value distributions.
- Investigate independent spatial communication channels.
- Compare full-rank and rank-deficient MIMO channels.
- Evaluate channel capacity across different SNR conditions.
- Understand the relationship between channel energy, rank, and capacity.
- Explore the mathematical foundations of MIMO precoding and combining.

## Mathematical Framework

### MIMO System Model

$$
\mathbf{y}=\mathbf{H}\mathbf{x}+\mathbf{n}
$$

where:

- H: MIMO channel matrix
- x: Transmitted signal vector
- y: Received signal vector
- n: Additive noise vector

### Singular Value Decomposition

$$
\mathbf{H}=\mathbf{U}\mathbf{\Sigma}\mathbf{V}^{H}
$$

where:

- U: Left singular vectors
- Sigma: Singular-value matrix
- V: Right singular vectors

SVD decomposes the MIMO channel into independent parallel spatial subchannels.

### MIMO Channel Capacity

For equal transmit power allocation and spatially white noise:

$$
C=\log_2\det\left(
\mathbf{I}+\frac{\rho}{N_t}\mathbf{H}\mathbf{H}^{H}
\right)
$$

Using singular values, the capacity can also be expressed as:

$$
C=\sum_{i=1}^{r}\log_2\left(
1+\frac{\rho}{N_t}\sigma_i^2
\right)
$$

where:

- rho: Signal-to-Noise Ratio (SNR)
- N_t: Number of transmit antennas
- sigma_i: Individual singular values
- r: Rank of the channel matrix

## Simulation Framework

```mermaid
flowchart TD
    A[MIMO Channel Matrix] --> B[Singular Value Decomposition]
    B --> C[Singular Value Analysis]
    B --> D[Channel Rank Analysis]
    C --> E[Capacity Calculation]
    D --> E
    E --> F[SNR-Based Performance Analysis]
    F --> G[Channel Configuration Comparison]
```

## Technical Concepts

- Singular Value Decomposition
- Eigenvalues and Eigenvectors
- Matrix Rank
- MIMO Channel Modeling
- Spatial Multiplexing
- Parallel Spatial Subchannels
- Precoding and Combining
- Channel Capacity
- Spectral Efficiency
- Signal-to-Noise Ratio

## Repository Structure

| File | Description |
|---|---|
| project.m | Initial MATLAB implementation |
| final_project.m | Final MATLAB simulation framework |
| SVD_MIMO_Final_Project.ipynb | Jupyter Notebook implementation and analysis |

## Tools and Technologies

- MATLAB
- Jupyter Notebook
- Linear Algebra
- Numerical Computing
- Digital Signal Processing
- Information Theory

## Key Theoretical Insights

- SVD provides a mathematical framework for decomposing MIMO channels into independent spatial subchannels.
- Channel rank determines the number of nonzero spatial modes.
- Channel capacity depends on the distribution of singular values, not just total channel energy.
- Multiple strong spatial modes can improve spectral efficiency through spatial multiplexing.

## Applications

- 5G and 6G Wireless Communications
- Massive MIMO
- Digital Beamforming
- MIMO Precoding
- Spatial Multiplexing
- Wireless Physical Layer Design
- Communication System Optimization

## Project Context

Graduate Linear Algebra course project exploring the application of mathematical techniques to wireless communication systems.
