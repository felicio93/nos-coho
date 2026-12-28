"""compare mode `fixmaps`: D{id}/D{id}_fix/<name>.jpg of every run, one panel per run."""

import argparse  # noqa: F401
import sys  # noqa: F401
from functools import partial  # noqa: F401
from pathlib import Path  # noqa: F401

from coho.evaluation import plot_common as pc  # noqa: F401
from coho.compare.common import *  # noqa: F401,F403


def run_fixmaps(a):
    """D{id}/D{id}_fix/<name>.jpg of every run, one panel per run."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.image as mpimg

    root, pids = Path(a.root), [str(p) for p in a.runs]
    labels = a.labels or [f"M{p}" for p in pids]
    dirs = [_mdir(root, p) / f"D{p}" / f"D{p}_fix" for p in pids]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    names = sorted(f.name for f in dirs[0].glob("*.jpg"))
    if not names:
        sys.exit(f"ERROR: no .jpg in {dirs[0]} (run inspect_mesh first)")
    n = len(pids)
    ncol = 2 if n > 1 else 1
    nrow = (n + ncol - 1) // ncol
    for name in names:
        files = [d / name for d in dirs]
        imgs = [mpimg.imread(str(f)) if f.exists() else None for f in files]
        ref = next(i for i in imgs if i is not None)
        h, w = ref.shape[:2]
        pw = a.panel_width
        fig, axes = plt.subplots(nrow, ncol, squeeze=False,
                                 figsize=(pw * ncol, pw * h / w * nrow + 0.4 * nrow),
                                 constrained_layout=True)
        for k, ax in enumerate(axes.flat):
            ax.axis("off")
            if k >= n:
                continue
            if imgs[k] is None:
                ax.text(0.5, 0.5, f"{name}\nnot found", ha="center",
                        va="center", transform=ax.transAxes)
            else:
                ax.imshow(imgs[k])
            ax.set_title(labels[k], fontsize=12, fontweight="bold")
        f = out / f"fix_{Path(name).stem}.jpg"
        fig.savefig(f, dpi=a.dpi, format="jpeg", pil_kwargs={"quality": 88})
        plt.close(fig)
        miss = [labels[k] for k, i in enumerate(imgs) if i is None]
        print(f"  Written: {f}" + (f"  (missing in {', '.join(miss)})"
                                   if miss else ""))
