# ORG-sub · Subsampling in Large Graphs Using Ricci Curvature

**ICLR 2023** · Shushan Wu, Huimin Cheng, Jiazhang Cai, Ping Ma and Wenxuan Zhong

[Paper](https://openreview.net/forum?id=w9WUQkBvpI) · [PDF](https://openreview.net/pdf?id=w9WUQkBvpI) · [Slides](https://iclr.cc/media/iclr-2023/Slides/10973.pdf) · [Quick start](#quick-start) · [Original Python script](ORG_sub.py) · [Citation](#citation)

How many communities does a large network contain? Many community detection methods need this number as an input. Graph sampling can reduce the cost of estimating it, but a small sample may miss entire communities. **ORG-sub** uses changes in Ollivier–Ricci curvature to explore the network without knowing its community labels.

## How the sampler works

1. Start from a randomly chosen edge in an undirected graph.
2. Among neighboring edges that have not been traversed, choose the one whose curvature differs most from the current edge. This is the absolute difference in Equation 9 of the paper.
3. Collect the endpoints and return the induced subgraph on the sampled nodes.

Estimating the number of communities is a separate step. In [Section 4.2](https://openreview.net/pdf?id=w9WUQkBvpI#page=7), we draw several subgraphs, use network cross-validation to estimate the number of communities in each one, then average the estimates.

## Quick start

Try ORG-sub on a 1,000-node network. This example uses a [tested fork of Little Ball of Fur](https://github.com/SavannahWu99/littleballoffur/tree/06215bcab5b36ba9663e4fab0b4ef3ad60889f1f). The [upstream pull request](https://github.com/benedekrozemberczki/littleballoffur/pull/33) tracks the proposed integration.

In a fresh Python 3.11 environment, install the pinned version.

```bash
python -m pip install "numpy<2" "networkit==11.1" "networkx==3.6.1" "https://github.com/SavannahWu99/littleballoffur/archive/06215bcab5b36ba9663e4fab0b4ef3ad60889f1f.zip"
```

```python
import networkx as nx
from littleballoffur import ORGSampler

G = nx.barabasi_albert_graph(1000, 2, seed=11)
sampler = ORGSampler(number_of_nodes=500, seed=42)
subgraph = sampler.sample(G)
assert subgraph.number_of_nodes() == 500
```

The sampler accepts simple undirected NetworkX and NetworKit graphs with nodes numbered from `0` to `n - 1`. It measures distance in hops. To reuse precomputed edge curvatures, pass a mapping from edge pairs to scores as `sampler.sample(G, curvatures=scores)`.

This implementation uses a seeded tie-break and restarts at the sample boundary when possible. Individual draws can differ from the original research script.

## Original research examples

[ORG_sub.py](ORG_sub.py) contains the original Python implementation and a stochastic block model example. Running the script generates an 80-node graph with four blocks and requests an eight-node sample. The example stores the result in `sub_G`.

```bash
python ORG_sub.py
```

The original environment used Python 3.7, Little Ball of Fur 2.2.2, NetworkX >=2.0 and <2.7, and GraphRicciCurvature 0.5.3.1. The script runs the example on import. For a different graph, adapt the example at the end of the file.

[Est_number_of_communities_example.R](Est_number_of_communities_example.R) illustrates the separate community count estimation step. The driver expects a headerless adjacency matrix named `A_full.csv` and a configured R environment, including the parallel backend and an `estimate_mode` helper. The Python example does not generate this file.

## Real networks

[Download the adjacency matrices](real%20data.zip). The archive contains four networks from the paper.

| Network | File |
| --- | --- |
| Political books | `adj_polbook.csv` |
| Political blogs | `adj_polblog.csv` |
| Facebook | `adj_facebook.csv` |
| Cora | `adj_cora.csv` |

The paper also evaluates PubMed. Its adjacency matrix is absent from this archive.

## Citation

If you use ORG-sub, please cite the [ICLR paper](https://openreview.net/forum?id=w9WUQkBvpI).

```bibtex
@inproceedings{wu2023subsampling,
  title     = {Subsampling in Large Graphs Using {Ricci} Curvature},
  author    = {Wu, Shushan and Cheng, Huimin and Cai, Jiazhang and Ma, Ping and Zhong, Wenxuan},
  booktitle = {The Eleventh International Conference on Learning Representations},
  year      = {2023},
  url       = {https://openreview.net/forum?id=w9WUQkBvpI}
}
```

[Machine-readable citation](CITATION.cff) · [MIT license](LICENSE)
