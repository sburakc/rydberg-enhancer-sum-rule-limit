"""Common style of the figures. Usage: import plotstyle as st; st.build()
    a.plot(x, y, **st.REFERENCE); a.plot(x, y, **st.FIRST); a.plot(x, y, **st.SECOND)
The line widths are those of the printed figure: each figure is drawn at the column width of the journal and is not rescaled."""
BLUE, RED, GREEN, DARK, GREY = '#0072b2', '#d55e00', '#009e73', '#404040', '#a8a8a8'
ORANGE, PURPLE = '#e69f00', '#cc79a7'
THICK, STRIP, GUIDE, BAND = 1.1, 0.8, 0.6, 2.2     # pt: data curve, difference strip, guide, thin grey reference
DASHED, DASHDOT = (0, (3, 2)), (0, (5, 1.5, 1, 1.5))
SIGN = 3.6

REFERENCE = dict(color=GREY, lw=BAND, ls='-', zorder=1, solid_capstyle='butt')
FIRST = dict(color=BLUE, lw=THICK, ls='-', zorder=3)
SECOND = dict(color=RED, lw=THICK, ls=DASHED, zorder=4)
THIRD = dict(color=DARK, lw=THICK, ls=DASHDOT, zorder=3)


def build():
    import matplotlib as mpl
    mpl.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'Times'], 'mathtext.fontset': 'stix', 'font.size': 8,
                         'axes.labelsize': 8, 'legend.fontsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.linewidth': .6,
                         'lines.linewidth': THICK, 'lines.markersize': SIGN, 'pdf.fonttype': 42, 'xtick.direction': 'in', 'ytick.direction': 'in',
                         'xtick.top': True, 'ytick.right': True, 'legend.frameon': False})
