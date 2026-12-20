---
id: graph-neural-operators
title: Message passing on graphs as a discretised kernel integral (GNO, RIGNO, GAOT/MAGNO, GINO)
areas: [sciml]
prereqs: [operator-learning-encode-reconstruct, fourier-neural-operator]
confusable: [operator-transformers-attention, sparse-direct-fill-in]
shares_idea: [operator-transformers-attention, fourier-neural-operator, fe-construction-assembly, discrete-laplacian-spectrum, multigrid-two-grid, undirected-graph-separation]
sources: [sources/sciml/aise-slides/AISE25Lect9.pdf#p16, sources/sciml/aise-slides/AISE25Lect9.pdf#p17, sources/sciml/aise-slides/AISE25Lect9.pdf#p21, sources/sciml/aise-slides/AISE25Lect9.pdf#p22, sources/sciml/aise-slides/AISE25Lect9.pdf#p23, sources/sciml/aise-slides/AISE25Lect9.pdf#p24, sources/sciml/aise-slides/AISE25Lect9.pdf#p25, sources/sciml/aise-slides/AISE25Lect9.pdf#p29, sources/sciml/aise-slides/AISE25Lect10.pdf#p17, sources/sciml/aise-slides/AISE25Lect10.pdf#p18, sources/sciml/aise-slides/AISE25Lect10.pdf#p19, sources/sciml/aise-slides/AISE25Lect10.pdf#p20, sources/sciml/aise-slides/AISE25Lect10.pdf#p21, sources/sciml/aise-slides/AISE25Lect10.pdf#p22, sources/sciml/aise-slides/AISE25Lect10.pdf#p23, sources/sciml/aise-slides/AISE25Lect10.pdf#p24, sources/sciml/aise-slides/AISE25Lect10.pdf#p27, sources/sciml/aise-slides/AISE25Lect10.pdf#p29, sources/sciml/aise-slides/AISE25Lect10.pdf#p30, sources/sciml/aise-slides/AISE25Lect10.pdf#p31, https://github.com/camlab-ethz/AI_Science_Engineering/blob/main/Tutorial%2007%20-%20Introduction%20to%20Graph%20Neural%20Networks.ipynb]
---

## Statement

The move: for PDEs on unstructured meshes or point clouds (no uniform grid, so no FFT or plain convolution), replace the neural-operator kernel integral by a **sum over graph neighbours**, i.e. one round of message passing, and pay for global reach with an **encode-process-decode** design: a local graph operator maps the irregular input onto a small set of latent tokens or a latent grid, a cheap global processor (FNO, ViT/Swin, transformer) acts there, and a local graph operator decodes to any query point.

Generic message passing (sources/sciml/aise-slides/AISE25Lect9.pdf#p21): with $\mathcal N_i$ the neighbours of node $i$, MLPs $f,\Psi$, and a permutation-invariant aggregation $\bigoplus$,
$$h_i:=f\Big(v_i,\ \bigoplus_{j\in\mathcal N_i}\Psi(v_i,v_j)\Big).$$
Instances (#p22-p23): GCN $h_i=g\big(\sum_{j\in\mathcal N_i\cup\{i\}}\frac{1}{\sqrt{\tilde d_i\tilde d_j}}Wv_j\big)$ with $\tilde d_i=1+\sum_jA_{ij}$; GAT $h_i=g\big(\sum_{j\in\mathcal N_i\cup\{i\}}\alpha(v_i,v_j)Wv_j\big)$ with $\alpha$ a softmax weight.

Choosing $\Psi(v_i,v_j)=K(x_i,x_j)v_j\,w_j$ and $\bigoplus=\sum$ over $|x_j-x_i|\le r$ makes the layer a quadrature of the kernel integral $\int K(x,y,a(x),a(y))v(y)dy$ over a radius-$r$ ball (the "GNO" layer; this reading is the neural-operator paper's, from the U17 reading of Kovachki et al., and is taught directly here, the slides do not state it). GAOT's encoder (Lecture 10, #p20) makes the quadrature weights attentional: for a latent point $y$ and input points $x_k$ with $|y-x_k|\le r$,
$$\boxed{w_e(y)=\sum_{k}\alpha_k\,K\big(y,x_k,a(x_k)\big)\,\phi\big(a(x_k)\big),\qquad\alpha_k=\frac{e^{e_k}}{\sum_{k'}e^{e_{k'}}},\quad e_k=\frac{\langle W_qy,W_kx_k\rangle}{\sqrt{\bar d}}}$$
with MLPs $K,\phi$. The MAGNO encoder uses several radii $r_m$ and blends the scales by $\beta^m(y)=\mathrm{softmax}_m\Psi^m(y)$, $w_e(y)=\sum_m\beta^m(y)\hat w_e^m(y)$ (#p22).

Read it as: on a mesh, "convolution" becomes "weighted sum over nearby nodes with a learned, position-dependent weight"; since that is local, long-range structure has to come from a coarse latent stage.

## Why it works

1. **A kernel integral is a quadrature.** For a kernel concentrated on $|x-y|\le r$, $\int_{B_r(x)}K(x,y)v(y)\,dy\approx\sum_{x_j\in B_r(x)}K(x,x_j)v(x_j)\,w_j$ with quadrature weights $w_j$ (Nystrom); that is exactly one message-passing layer with $\Psi=K\cdot v_j\cdot w_j$. Quadrature weights depend on the (irregular) mesh, which is why GAOT lets attention choose them instead of fixing them (taught directly; GAOT's formula is #p20).
2. **Locality is the price.** One layer sees only radius-$r$ neighbours, so reaching across the domain takes many layers (slow, memory-bound) or a multiscale/regional graph. RIGNO uses multiscale regional graphs, temporal continuity and resolution invariance; its internals are not on the slides, only its results (#p24).
3. **Why graphs are accurate but slow.** The slide's diagnosis is "repeated sparse memory access", over two days of training for RIGNO (#p29, Lecture 10 #p16-p17); dense transformer blocks on a few latent tokens are fast on GPUs.
4. **Encode-process-decode fixes both.** Encoder: input point cloud $\to$ latent tokens/grid (local, attention-weighted quadrature, multi-scale). Processor: ViT/Swin if the latent is a Cartesian grid (so patching applies), a standard sequence transformer if unstructured. Decoder: MAGNO again, evaluated at **any** query point $y\in D$, which gives the neural-field property (#p23-p24). GINO is the single-scale special case: GNO encoder/decoder around an FNO processor (#p24).
5. **Geometry has to be fed in.** Besides coordinates, GAOT adds signed distance functions and local statistics $g_m(y)$: neighbour count, mean and variance of neighbour distances, anisotropy through principal components of the distance covariance matrix (#p21).

## Variants and scaling up

- **Other ways to handle arbitrary domains** (Lecture 9 #p17): mask the domain into a Cartesian box and use FNO/CNO; direct spectral evaluation (DSE, Lingsch et al. 2024) of the FNO's Fourier basis on non-uniform points; GNNs. The lecture's ordering of accuracy is in the RIGNO tables below.
- **Graph attention** (GAT) inside the layer is the same idea as the attention weights $\alpha_k$ in the GAOT encoder: normalised, query-key scores over a neighbourhood, [[operator-transformers-attention]] restricted to the ball.
- **Bridge to numerical analysis** (taught directly, not on the slides): summing over mesh neighbours is the same data-flow as assembling a finite-element or finite-difference operator ([[fe-construction-assembly]]); the GCN normalisation $\tilde D^{-1/2}\tilde A\tilde D^{-1/2}$ is a Laplacian-smoothing step on the graph ([[discrete-laplacian-spectrum]]), and coarse latent graphs play the role of the coarse level in [[multigrid-two-grid]].

## Recognition

- Input is a mesh with irregular spacing or a point cloud, outputs wanted at arbitrary points: graph operator, encode-process-decode, neural-field decoder.
- Asked to compare accuracy vs efficiency of GNO/RIGNO vs GAOT vs Transolver: graphs are accurate but memory-bound; latent-token transformers are dense and fast.
- Telling apart from [[operator-transformers-attention]]: that concept is global attention on a grid of tokens; this one is local aggregation on arbitrary points, with attention only as the choice of quadrature weights.
- Telling apart from [[sparse-direct-fill-in]]: the "graph" there is the sparsity pattern of a matrix and the separator theory of [[undirected-graph-separation]]; here it is a learned computational graph.

## Applications

- **GCN / GAT** formulas (sources/sciml/aise-slides/AISE25Lect9.pdf#p22-p23; Lecture 10 #p9-p10).
- **RIGNO vs baselines**, error in %, FNO-DSE / GeoFNO / GINO / RIGNO: NS-SVS 26.0 / 9.75 / 1.19 / 0.56; flow past airfoils 1.99 / 4.48 / 2.00 / 1.09; plasticity 4.81 / 5.53 / 4.38 / 4.31; waves in a circle 5.52 / 13.1 / 5.82 / 5.35 (#p25-p28); accurate but more than two days of training (#p29).
- **GAOT** vs RIGNO/GINO/Transolver on a radar plot of accuracy, robustness, throughput, latency and scaling (Lecture 10 #p17, #p25-p28; plots figure-only).
- **Industrial 3-D**: DrivAerNet++ (8K cars), DrivAerML (500 cars, HR-LES), NASA CRM aircraft (#p29-p31; the benchmark numbers quoted in the U18 proposal, e.g. GAOT 0.110/0.156 vs FigConvNet 0.122/0.222 on DrivAerNet++, are figure-only on the slides and were not re-checked here).
- **[tutorial] AISE Tutorial 7 (Introduction to GNNs)**: PyTorch-Geometric message passing, sparse edge-index representation (tutorial; read by the U18 proposal, not re-checked here; no official solution).

Note (errata): Lecture 10 slide titles spell the processor and decoder "GOAT". RIGNO's regional graph and edge masking are not described in the extracted slide text.

## Facets

- statement
- derivation
- recognition
- applications
- mpnn-message-aggregate-update
- permutation-invariance
- gcn-symmetric-normalisation
- gat-attention-weights
- gno-nystrom-radius-ball
- encode-process-decode
- latent-tokens
- multiscale-radii
- geometry-embeddings-sdf
- neural-field-decoder
- arbitrary-domain-options
- efficiency-memory-access

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
