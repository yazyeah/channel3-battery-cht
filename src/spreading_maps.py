"""Draw the change caused by preserving or suppressing the spatial base pattern."""
import numpy as np
from matplotlib.colors import Normalize
from plates import new, save, panel, cm, FIG, ROOT, INK
from spreading import V
from audit import readj, write, sha


def diagram(rep, folder):
    info = readj(V / ("result_" + rep + ".json"))
    fig = new(160, 107)
    with np.load(V / ("fields_"+rep+".npz")) as data:
        temperatures = data["difference"]
        mean = info["mean_K"]
        inputs = [
            (data["base"] - mean, "Base (K)", (-1.25, 1.25), cm.vik),
            (temperatures[3], r"$z = 5.82$ mm (K)", (-1., 1.), cm.vik),
            (temperatures[9], r"$z = 18.05$ mm (K)", (-.25, .25), cm.vik),
            (temperatures[21]*1e3, r"$z = 55.70$ mm (mK)", (-15., 15.), cm.vik),
            (temperatures[32]*1e3, r"$z = 91.86$ mm (mK)", (-3., 3.), cm.vik),
            (data["gain"]*1.e6, r"Face sensitivity ($10^{-6}$ K/K)", (178., 190.), cm.batlow),
        ]
    scales = []
    for j, (T, title, limits, cmap) in enumerate(inputs):
        lo, hi = limits
        assert T.shape == (72, 34) and T.min() >= lo and T.max() <= hi
        assert np.all(np.isfinite(T))
        x, y = .070 + (j % 2)*.487, .704 - (j // 2)*.303
        w = .350
        h = w*160/107*148/336
        ax = fig.add_axes([x,y,w,h])
        im = ax.imshow(T.T, origin="lower", cmap=cmap, norm=Normalize(lo,hi),
                       extent=(15,351,-74,74), interpolation="nearest", resample=False)
        assert np.array_equal(np.asarray(im.get_array()), T.T)
        ax.set_yticks([-60,0,60])
        ax.set_xticks([50,100,150,200,250,300,350])
        if j < 4:
            ax.set_xticks([])
        else:
            ax.set_xlabel(r"$x$ (mm)", labelpad=.75)
        if j % 2 == 0:
            ax.set_ylabel(r"$y$ (mm)", labelpad=1.)
        ax.tick_params(labelsize=7.3, length=1.7, pad=1.5)
        for edge in ax.spines.values():
            edge.set_visible(True)
            edge.set_linewidth(.38)
        panel(ax, "abcdef"[j], title, y=1.038)
        cb = fig.colorbar(im, cax=fig.add_axes([x+w+.012,y,.0095,h]), ticks=np.linspace(lo,hi,3))
        cb.ax.tick_params(length=1.75, pad=1.5, labelsize=7.45)
        scales.append(dict(label=title, smallest=T.min(), largest=T.max(), limits=limits, cmap=cmap.name))
    fig.canvas.draw()
    bounds = fig.get_tightbbox(fig.canvas.get_renderer())
    assert bounds.x0 > 0 and bounds.y0 > 0 and bounds.x1 < fig.get_figwidth() and bounds.y1 < fig.get_figheight(),bounds
    save(fig, "spreading", folder)
    return scales


if __name__ == "__main__":
    b_folder = ROOT/"review/appendix_b"
    a = diagram("a", FIG)
    b = diagram("b", b_folder)
    assert a == b
    assert sha(FIG/"spreading.png") == sha(b_folder/"spreading.png")
    write(V/"maps.json",dict(axes=a, figure=sha(FIG/"spreading.pdf"), identical=True))
    print("Matched six maps.")
