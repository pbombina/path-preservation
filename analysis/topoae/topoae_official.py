"""Topological autoencoder (TopoAE) and plain autoencoder, using the authors' official code.

Code: Moor, Horn, Rieck & Borgwardt (2020), Topological Autoencoders, ICML.
      https://github.com/BorgwardtLab/topological-autoencoders  (BSD-3; commit 203e94a)
Used unchanged: the TopoAE model and loss (src/models/approx_based.py:
TopologicallyRegularizedAutoencoder with TopologicalSignatureDistance, match_edges="symmetric"),
the plain autoencoder (src/models/vanilla.py: VanillaAutoencoderModel), the 0-dimensional
persistence computation (src/topology.py) and the training loop (src/training.py: TrainingLoop).
Architecture: the authors' MLP for their non-image benchmark (MLPAutoencoder_Spheres:
d-32-32-2 with batch norm, mirrored decoder), with the input width set to our d.
Hyperparameters: the authors' best runs for that benchmark
(experiments/train_model/best_runs/Spheres/*.json); 100 epochs, Adam, weight decay 1e-5.
Deviation: all cells are used for training (no 15% validation split / early stopping),
because every cell needs an embedding.

Usage (from analysis/):  python topoae/topoae_official.py <path to topological-autoencoders>
Writes topoae/emb_<linear|cyclic>_<TOPOAE|AE>_s<seed>.csv and topoae/training_log_official.csv.
"""
import sys
import types

import numpy as np
import pandas as pd
import torch
from torch import nn
from torch.utils.data import TensorDataset

REPO = sys.argv[1]
sys.path.insert(0, REPO)

# Stub imports the official package pulls in but we do not use (competitor methods, image datasets).
comp = types.ModuleType("src.models.competitors")
comp.Isomap = comp.PCA = comp.TSNE = comp.UMAP = None
sys.modules["src.models.competitors"] = comp
ds = types.ModuleType("src.datasets"); ds.__path__ = []
spl = types.ModuleType("src.datasets.splitting"); spl.split_dataset = None
sys.modules["src.datasets"] = ds
sys.modules["src.datasets.splitting"] = spl

from src.models import submodules                                   # noqa: E402
from src.models.approx_based import TopologicallyRegularizedAutoencoder  # noqa: E402
from src.models.vanilla import VanillaAutoencoderModel              # noqa: E402
from src.training import TrainingLoop                               # noqa: E402


class MLPAutoencoder_Input(submodules.MLPAutoencoder_Spheres):
    """MLPAutoencoder_Spheres with the input width (101 there) set to d."""

    def __init__(self, d):
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Linear(d, 32), nn.BatchNorm1d(32), nn.ReLU(True),
            nn.Linear(32, 32), nn.BatchNorm1d(32), nn.ReLU(True),
            nn.Linear(32, 2))
        self.decoder = nn.Sequential(
            nn.Linear(2, 32), nn.BatchNorm1d(32), nn.ReLU(True),
            nn.Linear(32, 32), nn.BatchNorm1d(32), nn.ReLU(True),
            nn.Linear(32, d))


submodules.MLPAutoencoder_Input = MLPAutoencoder_Input

# Authors' best runs on Spheres
HP = {
    "TOPOAE": dict(lr=0.000272683866289072, batch=28, lam=0.43357738971723536),
    "AE":     dict(lr=0.000640628075404713, batch=84),
}
N_EPOCHS, WEIGHT_DECAY = 100, 1e-5
DATA = {"linear": "topoae/linear_input.csv", "cyclic": "topoae/cyclic_input.csv"}
SEEDS = [1, 2, 3]

log = []
for data, path in DATA.items():
    X = torch.as_tensor(pd.read_csv(path).to_numpy(dtype=np.float32))
    dset = TensorDataset(X, torch.zeros(len(X)))
    for method, hp in HP.items():
        for seed in SEEDS:
            torch.manual_seed(seed); np.random.seed(seed)
            ae_kwargs = {"d": X.shape[1]}
            if method == "TOPOAE":
                model = TopologicallyRegularizedAutoencoder(
                    lam=hp["lam"], autoencoder_model="MLPAutoencoder_Input",
                    ae_kwargs=ae_kwargs, toposig_kwargs={"match_edges": "symmetric"})
            else:
                model = VanillaAutoencoderModel(
                    autoencoder_model="MLPAutoencoder_Input", ae_kwargs=ae_kwargs)
            TrainingLoop(model, dset, N_EPOCHS, hp["batch"], hp["lr"],
                         weight_decay=WEIGHT_DECAY, device="cpu")()
            model.eval()
            with torch.no_grad():
                Z = model.encode(X).numpy()
                recon = ((model.decode(model.encode(X)) - X) ** 2).mean().item()
            pd.DataFrame(Z, columns=["X", "Y"]).to_csv(
                f"topoae/emb_{data}_{method}_s{seed}.csv", index=False)
            log.append(dict(data=data, method=method, seed=seed, recon_mse=recon))
            print(data, method, seed, f"recon MSE {recon:.4f}", flush=True)
pd.DataFrame(log).to_csv("topoae/training_log_official.csv", index=False)
print("torch", torch.__version__)
