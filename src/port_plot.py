"""Outlet refinement on the common support of all three faceted grids."""
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D
from plates import cm, new, save, INK


def draw(polygons, differences, out):
    w, h = 160., 86.
    fig = new(w, h)
    assert differences.shape == (3, 2, len(polygons), 2)
    sizes = [25., 350.]
    group = ['Medium − coarse', 'Fine − medium']
    variables = [r'Normal velocity change (mm s$^{-1}$)', 'Temperature change (mK)']
    for c, x0 in enumerate([39, 121]):
        fig.text(x0/w, 83.6/h, group[c], fontsize=9.5, weight='bold', ha='center', va='center')
        fig.add_artist(Line2D([(x0-36.5)/w, (x0+36.5)/w], [80.45/h]*2,
                             color=INK, lw=.45, transform=fig.transFigure))
        for j, x in enumerate([x0-25, x0, x0+25]):
            fig.text(x/w, 77.55/h, 'ABC'[j], fontsize=8.9, ha='center', va='center')
            for z, y in enumerate([63., 23.5]):
                ax = fig.add_axes([(x-11.65)/w, (y-11.65)/h, 23.3/w, 23.3/h])
                ax.set(xlim=(-5.09, 5.09), ylim=(-5.09, 5.09), aspect='equal')
                ax.axis('off')
                f = differences[j, c, :, z].round(5)
                assert np.abs(f).max() < sizes[z]
                norm = Normalize(-sizes[z], sizes[z])
                faces = PolyCollection(polygons, array=f, norm=norm, cmap=cm.vik, closed=True,
                                       linewidths=0., edgecolors='none', antialiased=False,
                                       rasterized=True)
                ax.add_collection(faces)
    for z, y in enumerate([45., 5.5]):
        lim = sizes[z]
        ax = fig.add_axes([64/w, y/h, 91/w, 2.35/h])
        cb = fig.colorbar(ScalarMappable(norm=Normalize(-lim, lim), cmap=cm.vik),
                          cax=ax, orientation='horizontal',
                          ticks=np.linspace(-lim, lim, 5), format='%g')
        cb.ax.tick_params(length=2.0, pad=1.9, labelsize=8.2)
        cb.outline.set_visible(False)
        fig.text(57/w, (y+.45)/h, variables[z], va='center', ha='right', fontsize=9.)
    fig.canvas.draw()
    b = fig.get_tightbbox(fig.canvas.get_renderer())
    assert b.x0 >= 0 and b.y0 >= 0 and b.x1 <= fig.get_figwidth() and b.y1 <= fig.get_figheight(), b
    save(fig, 'outlet_refinement', out)
