"""
Manim demonstration: representing a 1-D curve with finite-volume cell averages
versus a Legendre polynomial (functional) expansion.

Scenes
    FiniteVolume  brief: mesh + cell averages
    Derivation    f = sum a_i psi_i  ->  inner product with psi_j  ->
                  orthogonality  ->  a_j = <f, psi_j> / ||psi_j||_2^2,
                  with every inner product visualized as a signed area
    Refinement    N = p + 1 grows: FV refines while Legendre adds terms
                  (basis appears -> multiplied by a_p -> added to the sum),
                  and the L2 error of both is plotted against N

Render (from this directory, in the `manim` conda env):
    manim -pql functional_expansion.py Derivation
    manim -pqh functional_expansion.py FiniteVolume Derivation Refinement
"""

import numpy as np
from numpy.polynomial import legendre as leg
from manim import *

# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------


def target(x):
    """The curve being approximated on [-1, 1]: Gaussian + linear."""
    return 0.2 + 0.3 * x + 0.9 * np.exp(-(((x + 0.1) / 0.4) ** 2))


N_FV = 6  # cells in the FiniteVolume scene
J_DEMO = 2  # concrete j used in the derivation
N_DEMO = 4  # number of terms written out in the derivation
N_MAX = 20  # largest N = p + 1 in the Refinement scene
SLOW_STEPS = 3  # refinement steps animated at full speed; the rest go faster
FAST_FACTOR = 0.35  # run-time multiplier for the fast steps

F_COLOR = GREY_A
BASIS_COLOR = YELLOW
FV_COLOR = BLUE_C
LEG_COLOR = GREEN_C
POS_COLOR = TEAL_C  # positive area of an inner-product integrand
NEG_COLOR = RED_C  # negative area

Y_RANGE = [-1.25, 1.5, 0.5]

# --------------------------------------------------------------------------
# Numerics
# --------------------------------------------------------------------------

GX, GW = leg.leggauss(80)


def mesh_edges(n):
    return np.linspace(-1.0, 1.0, n + 1)


def P(i):
    return leg.Legendre.basis(i)


def inner(g, h):
    """int_{-1}^{1} g h dx for smooth g, h."""
    return np.sum(GW * g(GX) * h(GX))


def legendre_coeffs(n):
    """a_i = (2i+1)/2 * int_{-1}^{1} f P_i dx"""
    return np.array([(2 * i + 1) / 2 * inner(target, P(i)) for i in range(n)])


def legendre_sum(coeffs, m):
    """Partial sum using the first m Legendre terms."""
    if m == 0:
        return lambda x: np.zeros_like(x)
    c = np.asarray(coeffs[:m])
    return lambda x: leg.legval(x, c)


def cell_averages(n):
    e = mesh_edges(n)
    mids, halves = (e[:-1] + e[1:]) / 2, (e[1:] - e[:-1]) / 2
    return np.array([0.5 * np.sum(GW * target(m + h * GX)) for m, h in zip(mids, halves)])


def fv_profile(avgs):
    """Piecewise-constant profile from cell averages."""
    n = len(avgs)
    e = mesh_edges(n)
    avgs = np.asarray(avgs)

    def g(x):
        return avgs[np.clip(np.searchsorted(e, x, side="right") - 1, 0, n - 1)]

    return g


def l2_error(g, n_cells=1):
    """||f - g||_2 on [-1, 1], composite Gauss aligned with the mesh."""
    e = mesh_edges(n_cells)
    total = 0.0
    for a, b in zip(e[:-1], e[1:]):
        m, h = (a + b) / 2, (b - a) / 2
        x = m + h * GX
        total += h * np.sum(GW * (target(x) - g(x)) ** 2)
    return np.sqrt(total)


def sample_grid(max_cells):
    """Shared x-samples so every curve has identical point counts (smooth
    Transforms), with points straddling every cell face up to max_cells."""
    faces = np.concatenate([mesh_edges(n)[1:-1] for n in range(2, max_cells + 1)])
    eps = 1e-5
    return np.unique(np.concatenate([np.linspace(-1, 1, 801), faces - eps, faces + eps]))


GRID = sample_grid(max(N_FV, N_MAX))

# --------------------------------------------------------------------------
# Drawing helpers
# --------------------------------------------------------------------------


def curve_points(axes, g, y_clip=Y_RANGE):
    origin = axes.c2p(0, 0)
    ux = axes.c2p(1, 0) - origin
    uy = axes.c2p(0, 1) - origin
    ys = np.clip(g(GRID), y_clip[0] - 0.2, y_clip[1] + 0.2)
    return origin + GRID[:, None] * ux + ys[:, None] * uy


def graph(axes, g, color, width=4, opacity=1.0, y_clip=Y_RANGE):
    """Polyline of g(x) on GRID, mapped through (linear) axes."""
    pts = curve_points(axes, g, y_clip)
    return VMobject().set_points_as_corners(pts).set_stroke(color, width, opacity)


def area_under(axes, g, color, opacity=0.2, y_clip=Y_RANGE):
    pts = np.vstack([axes.c2p(-1, 0), curve_points(axes, g, y_clip), axes.c2p(1, 0)])
    return (VMobject().set_points_as_corners(pts).close_path()
            .set_stroke(width=0).set_fill(color, opacity))


def signed_area(axes, g, y_clip, opacity=0.55):
    """Integrand curve with its positive / negative area shaded."""
    return VGroup(
        area_under(axes, lambda x: np.maximum(g(x), 0), POS_COLOR, opacity, y_clip),
        area_under(axes, lambda x: np.minimum(g(x), 0), NEG_COLOR, opacity, y_clip),
        graph(axes, g, WHITE, width=2.5, y_clip=y_clip),
    )


def small_axes(x_length=2.6, y_length=1.5, y_range=(-1, 1, 1)):
    return Axes(x_range=[-1, 1, 1], y_range=list(y_range), x_length=x_length,
                y_length=y_length, tips=False,
                axis_config={"stroke_width": 1.5, "include_ticks": False})


def integrand_plot(g, y_range=(-1, 1, 1), **kw):
    ax = small_axes(y_range=y_range, **kw)
    return VGroup(ax, signed_area(ax, g, y_range))


def coef_tex(v):
    """Signed coefficient; switches to scientific notation once |v| < 0.01."""
    if abs(v) >= 0.01:
        return r"%+.3f\," % v
    e = int(np.floor(np.log10(abs(v))))
    return r"%+.2f \times 10^{%d}\," % (v / 10.0 ** e, e)


def caption(tex):
    return Tex(tex, font_size=32, color=GREY_B)


# --------------------------------------------------------------------------
# Scene 1: finite volume (brief)
# --------------------------------------------------------------------------


class FiniteVolume(Scene):
    def construct(self):
        n = N_FV
        e = mesh_edges(n)
        profile = fv_profile(cell_averages(n))

        title = Text("Finite volume: cell averages", font_size=34).to_edge(UP, buff=0.35)
        axes = Axes(
            x_range=[-1, 1, 0.5], y_range=Y_RANGE, x_length=7.4, y_length=5.6,
            tips=False, axis_config={"include_numbers": True, "font_size": 22},
        ).to_corner(DL, buff=0.45)
        f_curve = graph(axes, target, F_COLOR, width=3, opacity=0.7)
        f_label = MathTex("f(x)", color=F_COLOR, font_size=32).next_to(
            axes.c2p(0.2, target(0.2)), UR, buff=0.1)

        panel_x = axes.get_right()[0] + 0.5
        formula = MathTex(
            r"\bar f_i = \frac{1}{\Delta x}\int_{x_{i-1/2}}^{x_{i+1/2}} f(x)\,dx", font_size=32)
        formula.next_to(title, DOWN, buff=0.35).set_x(panel_x, direction=LEFT)

        err = MathTex(r"\|f - f_N\|_2 = %.5f" % l2_error(profile, n), font_size=30)
        err.move_to([panel_x, axes.get_bottom()[1] + 0.3, 0], aligned_edge=LEFT)

        faces = VGroup(*[
            DashedLine(axes.c2p(x, Y_RANGE[0]), axes.c2p(x, Y_RANGE[1]),
                       stroke_width=1.5, color=GREY_B, dash_length=0.08)
            for x in e
        ])
        steps = graph(axes, profile, FV_COLOR, width=5)
        fill = area_under(axes, profile, FV_COLOR)

        self.play(Write(title), run_time=0.6)
        self.play(Create(axes), run_time=0.7)
        self.play(Create(f_curve), FadeIn(f_label), run_time=0.9)
        self.play(Create(faces), Write(formula), run_time=0.9)
        self.play(Create(steps), FadeIn(fill), run_time=2.0)
        self.play(FadeIn(err), run_time=0.6)
        self.wait(2)


# --------------------------------------------------------------------------
# Scene 2: derivation of the coefficients
# --------------------------------------------------------------------------


class Derivation(Scene):
    def construct(self):
        j, nex = J_DEMO, N_DEMO
        EQ_Y, CAP_Y = 2.3, 1.2
        fs = 40
        psi_j = lambda x: P(j)(x)
        f_psi = lambda x: target(x) * psi_j(x)
        num_val = inner(target, P(j))
        den_val = inner(P(j), P(j))

        def eq(*parts, size=fs):
            m = MathTex(*parts, font_size=size)
            m.set_color_by_tex(r"\psi_j", BASIS_COLOR)
            m.set_color_by_tex(r"\psi_%d" % j, BASIS_COLOR)
            return m.move_to(UP * EQ_Y)

        cap = None

        def new_caption(tex):
            nonlocal cap
            c = caption(tex).move_to(UP * CAP_Y)
            anims = [FadeIn(c, shift=0.15 * UP)]
            if cap is not None:
                anims.append(FadeOut(cap, shift=0.15 * UP))
            cap = c
            return AnimationGroup(*anims)

        title = Text("Finding the coefficients", font_size=34).to_edge(UP, buff=0.3)

        # ---- 1. ansatz -----------------------------------------------------
        ansatz = eq("f(x)", "=", r"\sum_{i=0}^{N-1}", "a_i", r"\,\psi_i(x)")
        ansatz.shift(0.2 * DOWN)

        ax = Axes(x_range=[-1, 1, 0.5], y_range=[-1, 1.25, 0.5], x_length=6.4, y_length=3.0,
                  tips=False, axis_config={"include_numbers": True, "font_size": 20})
        ax.move_to(DOWN * 1.5 + LEFT * 1.2)
        yc = [-1, 1.25]
        f_curve = graph(ax, target, F_COLOR, width=3, y_clip=yc)
        f_lbl = MathTex("f(x)", font_size=30, color=F_COLOR).next_to(
            ax.c2p(0.2, target(0.2)), UR, buff=0.1)

        self.play(Write(title))
        self.play(Write(ansatz))
        self.play(Create(ax), Create(f_curve), FadeIn(f_lbl))
        self.wait()

        # ---- 2. inner product with psi_j ----------------------------------
        eq2 = eq(r"\int_{-1}^{1}", "f", r"\,\psi_j", r"\,dx", "=",
                 r"\int_{-1}^{1}", r"\sum_{i=0}^{N-1}", "a_i", r"\,\psi_i", r"\,\psi_j", r"\,dx")
        self.play(new_caption(r"multiply both sides by $\psi_j$ and integrate over $[-1, 1]$"))
        self.play(TransformMatchingShapes(ansatz, eq2), run_time=2)

        psi_curve = graph(ax, psi_j, BASIS_COLOR, width=3, y_clip=yc)
        psi_lbl = MathTex(r"\psi_%d = P_%d" % (j, j), font_size=30, color=BASIS_COLOR)
        psi_lbl.next_to(ax.c2p(1, psi_j(1.0)), RIGHT, buff=0.15)
        jtag = MathTex(r"\text{e.g. } j = %d" % j, font_size=30).next_to(ax, LEFT, buff=0.4)
        self.play(FadeIn(jtag), Create(psi_curve), FadeIn(psi_lbl))
        self.wait(0.5)

        prod = signed_area(ax, f_psi, yc)
        prod_lbl = MathTex(r"f\,\psi_%d" % j, font_size=30).next_to(
            ax.c2p(1, f_psi(1.0)), RIGHT, buff=0.15)
        val_lbl = MathTex(r"\int_{-1}^{1} f\,\psi_%d\,dx = %.3f" % (j, num_val), font_size=32)
        val_lbl.next_to(ax, RIGHT, buff=1.0)
        self.play(
            f_curve.animate.set_stroke(opacity=0.3), psi_curve.animate.set_stroke(opacity=0.3),
            FadeOut(f_lbl), FadeOut(psi_lbl),
            ReplacementTransform(VGroup(f_curve.copy(), psi_curve.copy()), prod[2]),
            FadeIn(prod_lbl), run_time=1.5,
        )
        self.play(FadeIn(prod[:2]), Write(val_lbl))
        self.wait()

        # ---- 3. pull sum + coefficients out -------------------------------
        eq3 = eq(r"\int_{-1}^{1}", "f", r"\,\psi_j", r"\,dx", "=",
                 r"\sum_{i=0}^{N-1}", "a_i", r"\int_{-1}^{1}", r"\,\psi_i", r"\,\psi_j", r"\,dx")
        self.play(new_caption(r"the $a_i$ are constants: pull them out of the integral"))
        self.play(TransformMatchingShapes(eq2, eq3), run_time=1.5)
        self.wait()

        # ---- 4. write the sum out for j = 2, N = 4 ------------------------
        numerator_plot = VGroup(ax, f_curve, psi_curve, prod, prod_lbl, val_lbl)
        lhs = MathTex(r"\int_{-1}^{1}", "f", r"\,\psi_%d" % j, r"\,dx", "=", font_size=34)
        terms, row = [], VGroup(lhs)
        for i in range(nex):
            t = MathTex("a_%d" % i, r"\int_{-1}^{1}", r"\psi_%d" % i, r"\,\psi_%d" % j,
                        r"\,dx", font_size=34)
            if i > 0:
                row.add(MathTex("+", font_size=34))
            terms.append(t)
            row.add(t)
        row.arrange(RIGHT, buff=0.18).move_to(UP * EQ_Y)
        if row.width > 13.4:
            row.scale_to_fit_width(13.4)
        for m in [lhs] + terms:
            m.set_color_by_tex(r"\psi_%d" % j, BASIS_COLOR)
        pluses = [m for m in row if m not in terms and m is not lhs]

        insets, ivals = [], []
        for i, t in enumerate(terms):
            g = lambda x, i=i: P(i)(x) * psi_j(x)
            ins = integrand_plot(g).next_to(t, DOWN, buff=1.4)
            lbl = MathTex(r"\int_{-1}^{1}\psi_%d\,\psi_%d\,dx" % (i, j), font_size=26)
            lbl.next_to(ins, UP, buff=0.1)
            v = inner(P(i), P(j))
            val = MathTex(r"= %.3f" % (0.0 if abs(v) < 1e-12 else v), font_size=30)
            val.next_to(ins, DOWN, buff=0.2)
            insets.append(VGroup(ins, lbl))
            ivals.append(val)

        self.play(new_caption(r"pick $j = %d$ and write out the sum ($N = %d$)" % (j, nex)),
                  FadeOut(numerator_plot), FadeOut(jtag))
        self.play(FadeTransform(eq3, row), run_time=1.5)
        self.play(LaggedStart(*[FadeIn(s, shift=0.2 * UP) for s in insets], lag_ratio=0.3),
                  run_time=2)
        self.wait(0.5)

        # ---- 5. orthogonality ---------------------------------------------
        self.play(new_caption(
            r"orthogonality: $\int_{-1}^{1}\psi_i\,\psi_j\,dx = 0$ for $i \neq j$"))
        self.play(LaggedStart(*[Write(v) for v in ivals], lag_ratio=0.3), run_time=2)
        self.wait(0.5)
        others = [i for i in range(nex) if i != j]
        crosses = [Cross(terms[i], stroke_width=4) for i in others]
        self.play(*[Create(c) for c in crosses],
                  *[terms[i].animate.set_opacity(0.4) for i in others],
                  *[insets[i].animate.set_opacity(0.3) for i in others])
        self.wait(0.5)

        eq5 = eq(r"\int_{-1}^{1}", "f", r"\,\psi_%d" % j, r"\,dx", "=",
                 "a_%d" % j, r"\int_{-1}^{1}", r"\,\psi_%d" % j, r"\,\psi_%d" % j, r"\,dx")
        keep = VGroup(insets[j], ivals[j])
        self.play(
            *[FadeOut(m) for m in crosses + pluses],
            *[FadeOut(terms[i]) for i in others],
            *[FadeOut(VGroup(insets[i], ivals[i])) for i in others],
            ReplacementTransform(VGroup(lhs, terms[j]), eq5),
            keep.animate.scale(1.3).move_to(DOWN * 1.0),
            run_time=1.5,
        )
        self.wait()

        # generalize back to j
        eq5j = eq(r"\int_{-1}^{1}", "f", r"\,\psi_j", r"\,dx", "=",
                  "a_j", r"\int_{-1}^{1}", r"\,\psi_j", r"\,\psi_j", r"\,dx")
        self.play(new_caption(r"the same holds for every $j$"))
        self.play(TransformMatchingShapes(eq5, eq5j), run_time=1.2)
        self.wait(0.5)

        # ---- 6. recognise the norm ----------------------------------------
        eq6 = eq(r"\int_{-1}^{1}", "f", r"\,\psi_j", r"\,dx", "=", "a_j", r"\,\|\psi_j\|_2^2")
        norm_val = MathTex(r"\|\psi_%d\|_2^2 = %.3f" % (j, den_val), font_size=30)
        norm_val.move_to(ivals[j])
        self.play(new_caption(r"$\int_{-1}^{1}\psi_j\,\psi_j\,dx = \|\psi_j\|_2^2$"))
        self.play(
            ReplacementTransform(eq5j[:6], eq6[:6]),
            ReplacementTransform(eq5j[6:], eq6[6]),
            ReplacementTransform(ivals[j], norm_val),
            run_time=1.5,
        )
        self.wait()

        eq7 = eq("a_j", "=", r"{\int_{-1}^{1} f\,\psi_j\,dx \over \|\psi_j\|_2^2}")
        self.play(new_caption(r"solve for $a_j$"))
        self.play(TransformMatchingShapes(eq6, eq7), run_time=1.5)

        # numerator / denominator as areas
        num_plot = integrand_plot(f_psi, x_length=3.2, y_length=1.6)
        den_plot = insets[j][0]
        bar = Line(LEFT * 1.9, RIGHT * 1.9)
        frac = VGroup(num_plot, bar, den_plot.copy().scale_to_fit_width(3.2))
        frac.arrange(DOWN, buff=0.25).move_to(LEFT * 1.6 + DOWN * 1.45)
        frac_lbls = VGroup(
            MathTex(r"\int_{-1}^{1} f\,\psi_%d\,dx" % j, font_size=28).next_to(frac[0], LEFT, buff=0.4),
            MathTex(r"\|\psi_%d\|_2^2" % j, font_size=28).next_to(frac[2], LEFT, buff=0.4),
        )
        a_val = MathTex(
            r"a_%d = {%.3f \over %.3f} = %.3f" % (j, num_val, den_val, num_val / den_val),
            font_size=36).next_to(frac, RIGHT, buff=0.9)
        self.play(
            ReplacementTransform(insets[j][0], frac[2]),
            FadeOut(insets[j][1]), FadeOut(norm_val),
            FadeIn(num_plot), Create(bar), run_time=1.5,
        )
        self.play(FadeIn(frac_lbls), Write(a_val))
        self.wait()

        # ---- 7. Legendre normalisation ------------------------------------
        eq8 = eq("a_j", "=", r"\frac{2j+1}{2}", r"\int_{-1}^{1} f\,\psi_j\,dx")
        self.play(new_caption(
            r"Legendre polynomials: $\|P_j\|_2^2 = \dfrac{2}{2j+1}$"))
        self.play(TransformMatchingShapes(eq7, eq8), run_time=1.5)
        box = SurroundingRectangle(eq8, color=LEG_COLOR, buff=0.2)
        self.play(Create(box))
        self.wait(3)


# --------------------------------------------------------------------------
# Scene 3: refinement with matched degrees of freedom
# --------------------------------------------------------------------------


class Refinement(Scene):
    def construct(self):
        a = legendre_coeffs(N_MAX)
        Ns = np.arange(1, N_MAX + 1)
        fv_err = [l2_error(fv_profile(cell_averages(N)), N) for N in Ns]
        leg_err = [l2_error(legendre_sum(a, N)) for N in Ns]

        # ---- layout -------------------------------------------------------
        def panel(name, color):
            ax = Axes(x_range=[-1, 1, 0.5], y_range=Y_RANGE, x_length=5.6, y_length=2.45,
                      tips=False, axis_config={"include_numbers": True, "font_size": 16,
                                               "line_to_number_buff": 0.12})
            lbl = Text(name, font_size=24, color=color)
            return ax, lbl

        ax_fv, lbl_fv = panel("Finite volume", FV_COLOR)
        ax_le, lbl_le = panel("Legendre", LEG_COLOR)
        VGroup(ax_fv, ax_le).arrange(DOWN, buff=0.95).to_corner(DL, buff=0.45)
        for ax, lbl in [(ax_fv, lbl_fv), (ax_le, lbl_le)]:
            lbl.next_to(ax, UP, buff=0.12).align_to(ax, LEFT)

        def err_readout(lbl, value):
            tr = ValueTracker(np.log10(value))  # animate in log space

            def sci():
                v = 10.0 ** tr.get_value()
                e = int(np.floor(np.log10(v)))
                return MathTex(r"\|f - f_N\|_2 = %.2f \times 10^{%d}" % (v / 10.0 ** e, e),
                               font_size=26).next_to(lbl, RIGHT, buff=0.5)

            return tr, always_redraw(sci)

        e0 = l2_error(lambda x: np.zeros_like(x))
        err_fv, ro_fv = err_readout(lbl_fv, e0)
        err_le, ro_le = err_readout(lbl_le, e0)

        y_min = int(np.floor(np.log10(min(min(fv_err), min(leg_err)))))
        conv = Axes(
            x_range=[-0.04, np.log10(N_MAX) + 0.04, 1], y_range=[y_min, 0, 1],
            x_length=5.2, y_length=5.2, tips=False,
            x_axis_config={"scaling": LogBase(), "include_ticks": False},
            y_axis_config={"scaling": LogBase(custom_labels=True), "include_numbers": True,
                           "font_size": 22},
        ).to_corner(DR, buff=0.6).shift(0.25 * LEFT)
        x_ticks = VGroup()
        for n in [k * 10 ** d for d in range(2) for k in range(1, 10)] + [20]:
            if n > N_MAX:
                continue
            major = n in (1, 10, 100)
            p0 = conv.c2p(n, 10.0 ** y_min)
            h = 0.1 if major else 0.05
            x_ticks.add(Line(p0 + h * UP, p0 + h * DOWN, stroke_width=2))
            if major:
                x_ticks.add(MathTex(r"10^{%d}" % round(np.log10(n)), font_size=22)
                            .next_to(p0, DOWN, buff=0.15))
        conv.add(x_ticks)
        conv_x = MathTex("N", font_size=28).next_to(x_ticks, DOWN, buff=0.15)
        conv_y = MathTex(r"\|f - f_N\|_2", font_size=28).rotate(PI / 2).next_to(
            conv.y_axis, LEFT, buff=0.55)

        counter_lbl = MathTex(r"N = p + 1 =", font_size=36)
        counter = Integer(0, font_size=36)
        VGroup(counter_lbl, counter).arrange(RIGHT, buff=0.15).to_edge(UP, buff=0.35)

        f_fv = graph(ax_fv, target, F_COLOR, width=2.5, opacity=0.7)
        f_le = graph(ax_le, target, F_COLOR, width=2.5, opacity=0.7)
        zero = lambda x: np.zeros_like(x)
        fv_curve = graph(ax_fv, zero, FV_COLOR, width=4)
        le_curve = graph(ax_le, zero, LEG_COLOR, width=4)

        self.play(Write(counter_lbl), FadeIn(counter))
        self.play(Create(ax_fv), Create(ax_le), Create(conv), FadeIn(lbl_fv), FadeIn(lbl_le),
                  Write(conv_x), Write(conv_y), run_time=1.5)
        self.play(Create(f_fv), Create(f_le), FadeIn(ro_fv), FadeIn(ro_le))
        self.add(fv_curve, le_curve)

        prev_pts = {}
        for N in Ns:
            p = N - 1
            rt = 1.0 if N <= SLOW_STEPS else FAST_FACTOR

            # FV refines to N cells while the new Legendre basis appears
            s = ValueTracker(1.0)
            basis = always_redraw(
                lambda p=p: graph(ax_le, lambda x: s.get_value() * P(p)(x), BASIS_COLOR, 3.5))
            anchor = ax_le.c2p(0.08, 1.3)
            term = always_redraw(lambda p=p: MathTex(
                coef_tex(s.get_value()) + r"\times\,\psi_{%d}(x)" % p,
                font_size=26, color=BASIS_COLOR).move_to(anchor, aligned_edge=LEFT))

            fv_new = graph(ax_fv, fv_profile(cell_averages(N)), FV_COLOR, width=4)
            self.play(
                counter.animate.set_value(N),
                Transform(fv_curve, fv_new),
                err_fv.animate.set_value(np.log10(fv_err[N - 1])),
                Create(basis), FadeIn(term),
                run_time=1.0 * rt,
            )
            self.wait(0.3 * rt)
            # multiply by coefficient
            self.play(s.animate.set_value(a[p]), run_time=1.3 * rt)
            self.wait(0.2 * rt)
            # add into the expansion, and plot both errors
            basis.clear_updaters()
            term.clear_updaters()
            le_new = graph(ax_le, legendre_sum(a, N), LEG_COLOR, width=4)

            dots = []
            for key, errs, col in [("fv", fv_err, FV_COLOR), ("le", leg_err, LEG_COLOR)]:
                pt = conv.c2p(N, errs[N - 1])
                dots.append(FadeIn(Dot(pt, radius=0.05, color=col), scale=0.5))
                if key in prev_pts:
                    dots.append(Create(Line(prev_pts[key], pt, stroke_width=3, color=col)))
                prev_pts[key] = pt

            self.play(
                Transform(basis, le_new.copy()),
                Transform(le_curve, le_new),
                FadeOut(term),
                err_le.animate.set_value(np.log10(leg_err[N - 1])),
                *dots,
                run_time=1.1 * rt,
            )
            self.remove(basis)

        legend = VGroup(*[
            VGroup(Line(ORIGIN, 0.4 * RIGHT, color=col, stroke_width=4),
                   Text(name, font_size=22, color=col)).arrange(RIGHT, buff=0.15)
            for col, name in [(FV_COLOR, "Finite volume"), (LEG_COLOR, "Legendre")]
        ]).arrange(DOWN, aligned_edge=LEFT, buff=0.15)
        legend.move_to(conv.c2p(1, 10.0 ** y_min), aligned_edge=DL).shift(0.3 * (UP + RIGHT))
        self.play(FadeIn(legend), run_time=0.6)
        self.wait(0.5)

        # ---- slopes -------------------------------------------------------
        # FV: least-squares slope over the asymptotic range, shown as a dashed fit
        tail = Ns >= N_MAX // 2
        k_fv, c_fv = np.polyfit(np.log(Ns[tail]), np.log(np.array(fv_err)[tail]), 1)
        line_fv = lambda n: 1.35 * np.exp(c_fv) * n ** k_fv  # just above the data
        n0, n1 = 4, N_MAX
        fit = DashedLine(conv.c2p(n0, line_fv(n0)), conv.c2p(n1, line_fv(n1)), color=WHITE,
                         stroke_width=2.5, dash_length=0.08)
        fit_lbl = MathTex(r"\mathcal{O}(N^{%.1f})" % k_fv, font_size=28, color=FV_COLOR)
        fit_lbl.next_to(interpolate(fit.get_start(), fit.get_end(), 0.6), UR, buff=0.1)
        self.play(Create(fit), FadeIn(fit_lbl))
        self.wait(0.5)

        # Legendre: no single slope -- secants over successive doublings steepen
        secants = VGroup()
        for na, nb in [(4, 8), (8, 16)]:
            ea, eb = leg_err[na - 1], leg_err[nb - 1]
            k = np.log(eb / ea) / np.log(nb / na)
            seg = DashedLine(conv.c2p(na, ea), conv.c2p(nb, eb), color=WHITE,
                             stroke_width=2.5, dash_length=0.08)
            lbl = MathTex(r"\sim N^{%.1f}" % k, font_size=28, color=LEG_COLOR)
            lbl.next_to(seg.get_center(), DL, buff=0.12)
            secants.add(VGroup(seg, lbl))
        self.play(LaggedStart(*[AnimationGroup(Create(sg[0]), FadeIn(sg[1]))
                                for sg in secants], lag_ratio=0.6), run_time=2.5)
        self.wait(3)
