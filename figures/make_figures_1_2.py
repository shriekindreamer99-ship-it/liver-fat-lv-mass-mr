"""Figures 1 and 2: Hepatic steatosis, obesity and cardiac remodelling: left ventricular mass follows body mass index rather than liver fat.

Run  python make_figures_1_2.py  (needs only matplotlib); it writes Figure1.pdf and Figure2.pdf beside this file.
Figure 1 is the study design. Figure 2 plots stored estimates: Table 2 and Supplementary Tables S4a, S4b, S5 and S6.
Nothing is refitted here. The text is set in Arial where it is installed, otherwise in the metrically identical Liberation Sans.
"""
from collections import namedtuple
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

BLUE, BLUE_L = '#247DB8', '#DCEBF7'                             # liver fat: line, fill
ORANGE, ORANGE_T, ORANGE_L = '#DC925E', '#9C5A2A', '#F8E7DA'    # BMI: line, text, fill
NAVY, RED = '#2D3C8C', '#D7263D'                                # primary analysis; headings
GREY_M, BAND, CHEV = '#8A949A', '#EFF6FB', '#9AC5E0'                # lines only, row shading, step arrows
MM = 1/25.4
STYLE = {'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'Helvetica', 'DejaVu Sans'], 'font.size': 8,
         'axes.labelsize': 8, 'xtick.labelsize': 7, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'xtick.major.size': 2.4,
         'axes.spines.top': False, 'axes.spines.right': False, 'axes.spines.left': False, 'mathtext.default': 'regular',
         'pdf.fonttype': 42, 'svg.fonttype': 'none', 'savefig.bbox': 'standard'}

# panel | group | label | outcome | exposure | beta | lower and upper 95% limits (PDFF or BMI, per 1-SD increase)
ESTIMATES = """
B|Primary|Model B (PDFF + BMI)|LV mass|PDFF|-0.25865144|-1.68804|1.1707372
B|Primary|Model B (PDFF + BMI)|LVEDV|PDFF|-0.061312266|-0.10954715|-0.01307738
B|Further adjustment|Model S (+ SBP)|LV mass|PDFF|-0.32903246|-1.8767732|1.2187082
B|Further adjustment|Model S (+ SBP)|LVEDV|PDFF|-0.062952968|-0.11925852|-0.0066474133
B|Further adjustment|Model T (+ T2D)|LV mass|PDFF|0.1398013|-1.2324795|1.5120821
B|Further adjustment|Model T (+ T2D)|LVEDV|PDFF|-0.054501478|-0.10157577|-0.007427183
B|Further adjustment|Model ST (+ SBP + T2D)|LV mass|PDFF|-0.4452675|-1.8437829|0.95324787
B|Further adjustment|Model ST (+ SBP + T2D)|LVEDV|PDFF|-0.05821385|-0.10625461|-0.010173091
A|Model B|BMI|LV mass|BMI|9.5212297|7.3256246|11.716835
A|Model B|BMI|LVEDV|BMI|0.20402474|0.12994161|0.27810786
A|Model B|Liver fat (PDFF)|LV mass|PDFF|-0.25865144|-1.68804|1.1707372
A|Model B|Liver fat (PDFF)|LVEDV|PDFF|-0.061312266|-0.10954715|-0.01307738
B|Instrument selection|LV mass data only|LV mass|PDFF|-0.28755431|-1.7152379|1.1401293
B|Instrument selection|BMI-adjusted PDFF GWAS|LV mass|PDFF|-0.27125882|-1.6892922|1.1467745
B|Instrument selection|BMI-adjusted PDFF GWAS|LVEDV|PDFF|-0.072663578|-0.11711511|-0.028212047
B|Instrument selection|GIANT BMI, selection|LV mass|PDFF|-0.30059048|-1.7684653|1.1672844
B|Instrument selection|GIANT BMI, selection|LVEDV|PDFF|-0.056256018|-0.10520759|-0.0073044454
B|Instrument selection|GIANT BMI, selection and estimation|LV mass|PDFF|-0.25559169|-1.8172034|1.30602
B|Instrument selection|GIANT BMI, selection and estimation|LVEDV|PDFF|-0.062676178|-0.11453743|-0.010814925
B|Instrument selection|Frequency tolerance 0.10|LV mass|PDFF|-0.30730316|-1.6876152|1.0730089
B|Instrument selection|Frequency tolerance 0.10|LVEDV|PDFF|-0.064862729|-0.11191193|-0.017813527
B|Instrument selection|Palindromic variants excluded|LV mass|PDFF|-0.272557|-1.7212092|1.1760952
B|Instrument selection|Palindromic variants excluded|LVEDV|PDFF|-0.060275991|-0.10870834|-0.011843638
B|Instrument selection|LD r² threshold 0.01|LV mass|PDFF|-0.086774832|-1.4486378|1.2750881
B|Instrument selection|LD r² threshold 0.01|LVEDV|PDFF|-0.059137476|-0.1065693|-0.011705656
B|Instrument selection|BMI P < 5 × 10⁻¹⁰|LV mass|PDFF|-0.41967456|-1.946881|1.1075319
B|Instrument selection|BMI P < 5 × 10⁻¹⁰|LVEDV|PDFF|-0.055722747|-0.10370115|-0.0077443429
B|Instrument selection|BMI P < 5 × 10⁻¹²|LV mass|PDFF|-0.46803073|-2.2181306|1.2820691
B|Instrument selection|BMI P < 5 × 10⁻¹²|LVEDV|PDFF|-0.052647976|-0.10558995|0.00029400332
B|Major liver fat loci removed|PNPLA3|LV mass|PDFF|0.51120345|-1.3598543|2.3822612
B|Major liver fat loci removed|TM6SF2|LV mass|PDFF|-0.59096408|-2.2707436|1.0888154
B|Major liver fat loci removed|PNPLA3 and TM6SF2|LV mass|PDFF|0.40995575|-2.1728977|2.9928092
B|Major liver fat loci removed|PNPLA3|LVEDV|PDFF|-0.088605021|-0.15161673|-0.025593311
B|Major liver fat loci removed|TM6SF2|LVEDV|PDFF|-0.056230212|-0.11309192|0.00063150017
B|Major liver fat loci removed|PNPLA3 and TM6SF2|LVEDV|PDFF|-0.10105441|-0.18812396|-0.013984848
B|Pleiotropy-robust, model B|MR-Egger|LV mass|PDFF|-0.8694369|-2.4273189|0.68844508
B|Pleiotropy-robust, model B|Weighted median|LV mass|PDFF|0.22860661|-1.4900989|1.9473121
B|Pleiotropy-robust, model B|MR-Egger|LVEDV|PDFF|-0.051880579|-0.10506804|0.0013068794
B|Pleiotropy-robust, model B|Weighted median|LVEDV|PDFF|-0.074908828|-0.13531862|-0.014499034
"""
Row = namedtuple('Row', 'panel group label outcome exposure beta lower upper')
ROWS = [Row(*r[:5], *map(float, r[5:])) for r in (x.split('|') for x in ESTIMATES.strip().splitlines())]

def draw_fig1(path, W=180, H=112.6):
    fig = plt.figure(figsize=(W*MM, H*MM)); fig.patch.set_facecolor('white')
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis('off')
    def T(x, y, s, **k):
        k.setdefault('fontsize', 8); k.setdefault('va', 'center'); k.setdefault('ha', 'center'); return ax.text(x, y, s, **k)
    def box(x, y, w, h, title, *detail, fc='white', ec=BLUE, lw=0.8, bold=True):
        """title in 8 pt, each detail line below it in 7 pt"""
        r = 0.9
        ax.add_patch(FancyBboxPatch((x+r, y+r), w-2*r, h-2*r, boxstyle=f'round,pad={r}', fc=fc, ec=ec, lw=lw, zorder=2))
        c = y + h/2 - len(detail)*3.1/2 + (0.15 if detail else 0.1)
        T(x+w/2, c, title, fontweight='bold' if bold else 'normal', zorder=3)
        for i, s in enumerate(detail): T(x+w/2, c+3.35+i*3.05, s, fontsize=7, zorder=3)
    def arrow(p, q, c='black', lw=0.8, ls='-', ms=7, rad=0.0):
        ax.add_patch(FancyArrowPatch(p, q, arrowstyle='-|>', mutation_scale=ms, color=c, lw=lw, ls=ls, shrinkA=0, shrinkB=0, zorder=2, joinstyle='miter', connectionstyle=f'arc3,rad={rad}'))

    # panel A: causal diagram
    T(0.3, 3.2, 'A', fontsize=10, fontweight='bold', ha='left')
    ym = 25.0
    box(8, ym-7.5, 38, 15, 'Genetic variants', '116 in model B', fc=BLUE_L)
    box(71, ym-17, 38, 11, 'Liver fat (PDFF)', fc=BLUE_L)
    box(71, ym+6, 38, 11, 'BMI', fc=ORANGE_L, ec=ORANGE)
    box(134, ym-7.5, 38, 15, 'LV structure', 'Cardiac MRI', fc=BLUE_L)
    arrow((46, ym-4), (70.6, ym-11.5), rad=-0.16); arrow((46, ym+4), (70.6, ym+11.5), rad=0.16)
    arrow((109, ym-11.5), (133.5, ym-4), BLUE, 1.4, ms=9, rad=-0.16); arrow((109, ym+11.5), (133.5, ym+4), ORANGE, 1.4, ms=9, rad=0.16)
    arrow((46, ym), (133.6, ym), GREY_M, 0.8, ls=(0, (3, 2)))
    T(90, ym-2.0, 'Potential horizontal pleiotropy', fontsize=7)
    T(135, ym-16.6, 'Effect of liver fat\nconditional on BMI', color=BLUE, linespacing=1.15)
    T(135, ym+16.6, 'Effect of BMI\nconditional on liver fat', color=ORANGE_T, linespacing=1.15)

    # panel B: four steps; the positive control sits with the outcomes, the sensitivity analyses with the models
    T(0.3, 49.2, 'B', fontsize=10, fontweight='bold', ha='left')
    yb, wb, gap, m, hh = 52.8, 41.0, 5.2, 2.2, 49.2; xs = [0.3+i*(wb+gap-0.05) for i in range(4)]; hb = 7.6+hh+2.4; t0, wi = yb+7.6, wb-2*m
    for x, t in zip(xs, ('Step 1: Exposures', 'Step 2: Model B variants', 'Step 3: Multivariable MR', 'Step 4: Outcomes')):
        ax.add_patch(FancyBboxPatch((x+1, yb+1), wb-2, hb-2, boxstyle='round,pad=1', fc='none', ec='black', lw=0.7, ls=(0, (4, 2, 1, 2)), zorder=1))
        T(x+m, yb+4.1, t, ha='left', fontweight='bold', fontstyle='italic', color=RED)
    for x in xs[:3]:
        c, y = x+wb+(gap-0.05)/2, yb+hb/2
        ax.add_patch(Polygon([(c-1.3, y-1.9), (c+1.5, y), (c-1.3, y+1.9)], fc=CHEV, ec='none'))
    x = xs[0]+m
    box(x, t0, wi, 14.4, 'Liver fat (PDFF)', 'UK Biobank MRI', 'n = 36 394', fc=BLUE_L)
    box(x, t0+17.4, wi, 14.4, 'BMI', 'Estonian Biobank', 'n = 204 747', fc=ORANGE_L, ec=ORANGE)
    box(x, t0+34.8, wi, 14.4, 'SBP and T2D', 'UK Biobank, FinnGen R12', 'Models S, T and ST')
    x = xs[1]+m
    for y, h, fc, ln in ((0, 12, 'white', ('220 candidates', '12 PDFF, 208 BMI')), (17.4, 14.4, BLUE_L, ('Harmonisation', 'LD pruning within 10 Mb', 'Retained pairs: r² < 0.001')), (37.2, 12, BLUE_L, ('116 retained', '8 PDFF, 108 BMI'))):
        box(x, t0+y, wi, h, *ln, fc=fc)
        if y: arrow((x+wi/2, t0+y-5.4), (x+wi/2, t0+y-0.2), ms=6)
    x = xs[2]+m
    box(x, t0, wi, 6.6, 'Model B: PDFF + BMI', fc=BLUE_L, ec=NAVY, lw=1.2)
    for i, s in enumerate(('Model S: + SBP', 'Model T: + T2D', 'Model ST: + SBP + T2D')): box(x, t0+8.5+i*7.7, wi, 5.8, s, bold=False)
    box(x, t0+31.6, wi, 17.6, 'Sensitivity analyses', 'Alternative instruments', 'Major liver fat loci removed', 'MR-Egger, weighted median', 'LV mass index, leave-one-out', ec=GREY_M)
    x, y = xs[3]+m, t0
    for h, fc, ec, lw, ln in ((9.2, BLUE_L, NAVY, 1.2, ('Primary', 'LV mass (g)')), (9.2, 'white', BLUE, 0.8, ('Secondary', 'LVEDV, wall thickness')),
                              (11.8, 'white', BLUE, 0.8, ('Exploratory', 'Strain rates', 'Mass-to-volume ratio')), (11.8, 'white', GREY_M, 0.8, ('Positive control', 'Liver fibrosis and cirrhosis', 'FinnGen R12, 2653 cases'))):
        box(x, y, wi, h, *ln, fc=fc, ec=ec, lw=lw); y += h+2.4
    fig.savefig(path); return fig


def draw_fig2(path, W=180, H=165.4):
    fig = plt.figure(figsize=(W*MM, H*MM)); fig.patch.set_facecolor('white')
    X = lambda x: x/W
    Y = lambda y: 1 - y/H
    def T(x, y, s, **k):
        k.setdefault('fontsize', 8); k.setdefault('va', 'center'); k.setdefault('ha', 'left'); return fig.text(X(x), Y(y), s, **k)
    cols = {'LV mass': (55.5, 55), 'LVEDV': (120.5, 55)}
    heads = {'LV mass': 'LV mass', 'LVEDV': 'LV end-diastolic volume'}
    num = lambda v, k: f'{v:.{k}f}'.replace('-', '\u2212')
    est = lambda r, k: f'{num(r.beta, k)} ({num(r.lower, k)} to {num(r.upper, k)})'

    # panel A: both exposures in model B
    T(0.3, 3.2, 'A', fontsize=10, fontweight='bold'); T(5.5, 3.2, 'BMI and liver fat in one model', fontweight='bold', fontstyle='italic', color=RED)
    top, hgt = 6.5, 25.5; yrow = {'BMI': 13.4, 'Liver fat (PDFF)': 25.2}
    for lab, y in yrow.items(): T(5.5, y, lab)
    lim = {'LV mass': (-2.6, 12.6), 'LVEDV': (-0.13, 0.302)}; tick = {'LV mass': range(-2, 13, 2), 'LVEDV': (-0.1, 0, 0.1, 0.2, 0.3)}
    ptxt = {('BMI', 'LV mass'): r'P = 1.9 × $10^{-17}$', ('BMI', 'LVEDV'): r'P = 6.7 × $10^{-8}$',
            ('Liver fat (PDFF)', 'LV mass'): 'P = 0.72; HC3 P = 0.78', ('Liver fat (PDFF)', 'LVEDV'): 'P = 0.013; HC3 P = 0.063'}
    for out, (x0, w) in cols.items():
        T(x0, 3.2, heads[out], fontweight='bold')
        ax = fig.add_axes([X(x0), Y(top+hgt), w/W, hgt/H]); ax.set_xlim(*lim[out]); ax.set_ylim(top+hgt, top)
        ax.axvline(0, color=GREY_M, lw=0.7, ls=(0, (3, 2)), zorder=1)
        k, u = (2 if out == 'LV mass' else 3), (lim[out][1]-lim[out][0])/w
        for r in (r for r in ROWS if r.panel == 'A' and r.outcome == out):
            y, bmi = yrow[r.label], r.exposure == 'BMI'; c = ORANGE if bmi else NAVY
            ax.plot([r.lower, r.upper], [y, y], color=c, lw=1.8, solid_capstyle='butt', zorder=3)
            ax.plot(r.beta, y, 'o' if bmi else 'D', ms=6.4 if bmi else 5.8, color=c, mec='white', mew=0.5, zorder=4)
            if bmi:
                ax.text(r.beta, y-3.5, est(r, k), fontsize=8, ha='center', va='center')
                ax.text(r.beta, y+3.5, ptxt[r.label, out], fontsize=7, ha='center', va='center')
            else:
                xt = max(r.upper, 0) + 2.2*u
                ax.text(xt, y-1.6, est(r, k), fontsize=8, ha='left', va='center')
                ax.text(xt, y+1.9, ptxt[r.label, out], fontsize=7, ha='left', va='center')
        ax.set_xticks(list(tick[out])); ax.set_yticks([])
        ax.set_xticklabels([num(t, 0 if out == 'LV mass' else 1) if t else '0' for t in tick[out]])
        ax.set_xlabel('β (95% CI), g per SD of exposure' if out == 'LV mass' else 'β (95% CI), SD per SD of exposure', labelpad=2)

    # panel B: the liver fat estimate in every other analysis
    y0, pitch, yt = 50.6, 4.55, 46.8
    T(0.3, yt, 'B', fontsize=10, fontweight='bold'); T(5.5, yt, 'Liver fat across models', fontweight='bold', fontstyle='italic', color=RED)
    b = [r for r in ROWS if r.panel == 'B']; lines, y, bands = {}, y0, []
    for g in ('Primary', 'Further adjustment', 'Instrument selection', 'Major liver fat loci removed', 'Pleiotropy-robust, model B'):
        s = y; T(2.5, y+pitch/2, 'Primary model' if g == 'Primary' else g, fontweight='bold'); y += pitch
        for lab in dict.fromkeys(r.label for r in b if r.group == g):
            T(5.5, y+pitch/2, lab.replace('10⁻¹⁰', r'$10^{-10}$').replace('10⁻¹²', r'$10^{-12}$')); lines[g, lab] = y+pitch/2; y += pitch
        if g in ('Further adjustment', 'Major liver fat loci removed'): bands.append((s, y))
    y1 = y + 0.8
    for s, e in bands: fig.add_artist(Rectangle((X(0.5), Y(e)), (W-1)/W, (e-s)/H, transform=fig.transFigure, fc=BAND, ec='none', zorder=-5))
    lim = {'LV mass': (-3, 3.15), 'LVEDV': (-0.2, 0.0165)}; tick = {'LV mass': range(-3, 4), 'LVEDV': (-0.2, -0.15, -0.1, -0.05, 0)}
    for out, (x0, w) in cols.items():
        T(x0, yt, heads[out], fontweight='bold')
        ax = fig.add_axes([X(x0), Y(y1), w/W, (y1-y0)/H]); ax.patch.set_alpha(0); ax.set_xlim(*lim[out]); ax.set_ylim(y1, y0)
        ax.axvline(0, color=GREY_M, lw=0.7, ls=(0, (3, 2)), zorder=1)
        q = {(r.group, r.label): r for r in b if r.outcome == out}
        for key, yy in lines.items():
            if key not in q:
                ax.text(q['Primary', 'Model B (PDFF + BMI)'].beta, yy, 'n.a.', ha='center', va='center', fontsize=7); continue
            r, prim = q[key], key[0] == 'Primary'; c = NAVY if prim else BLUE
            ax.plot([r.lower, r.upper], [yy, yy], color=c, lw=1.8 if prim else 1.1, solid_capstyle='butt', zorder=3)
            ax.plot(r.beta, yy, 'D' if prim else 'o', ms=5.8 if prim else 4.4, color=c, mec='white', mew=0.5 if prim else 0.4, zorder=4)
        ax.set_xticks(list(tick[out])); ax.set_yticks([])
        ax.set_xticklabels([num(t, 0 if out == 'LV mass' else 2) if t else '0' for t in tick[out]])
        ax.set_xlabel('β (95% CI), g per SD of PDFF' if out == 'LV mass' else 'β (95% CI), SD per SD of PDFF', labelpad=2)
    fig.savefig(path); return fig


if __name__ == '__main__':
    here = Path(__file__).resolve().parent
    with mpl.rc_context(STYLE):
        plt.close(draw_fig1(here/'Figure1.pdf')); plt.close(draw_fig2(here/'Figure2.pdf'))
