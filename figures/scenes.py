#!/usr/bin/env python3
"""Three-dimensional views of the computed fields in Figs. 1(b) and 4(a).

The views are rendered with PyVista from data/fields/block.npz and data/fields/two.npz (fig1_scene.py, fig4_scene.py) and stored
without loss as figures/scenes/fig1.png and fig4.png; the json files next to them hold the pixel positions of the labels.  The figure
scripts read the stored views, so that Figs. 1 and 4 can be drawn without PyVista.

    python figures/scenes.py --render [folder]    # render the views again (default folder: figures/out)
"""
import json, pathlib, sys
import numpy as np
from PIL import Image

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
FIELD = {"fig1": "block", "fig4": "two"}
VMAX = {"fig1": 50, "fig4": 50}


def render(name, vmax):
    """View from the field data: (image, label positions, record of the field run)."""
    if name == "fig1":
        import fig1_scene
        return fig1_scene.view(vmax=vmax)[:3]
    import fig4_scene
    return fig4_scene.view(vmax=vmax)


def view(name, vmax):
    """Stored view: (image, label positions, record of the field run).  Rendered again if the color range differs from the stored one."""
    d = json.loads((HERE / "scenes" / (name + ".json")).read_text())
    if d["vmax"] != vmax:
        return render(name, vmax)
    im = np.array(Image.open(HERE / "scenes" / (name + ".png")))
    r = json.loads((HERE.parent / "data" / "fields" / (FIELD[name] + ".json")).read_text())
    return im, {k: np.array(v) for k, v in d["labels"].items()}, r


def save(folder):
    folder = pathlib.Path(folder); folder.mkdir(parents=True, exist_ok=True)
    for name, vmax in VMAX.items():
        im, labels, _ = render(name, vmax)
        Image.fromarray(im).save(folder / (name + ".png"), optimize=True)
        json.dump({"vmax": vmax, "size": [im.shape[1], im.shape[0]], "labels": {k: np.array(v, float).tolist() for k, v in labels.items()}},
                  open(folder / (name + ".json"), "w"), indent=1)
        print("written:", folder / (name + ".png"))


if __name__ == "__main__":
    if "--render" not in sys.argv:
        sys.exit(__doc__)
    k = sys.argv.index("--render") + 1
    save(sys.argv[k] if len(sys.argv) > k else HERE / "out")
