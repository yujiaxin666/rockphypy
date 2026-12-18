"""
Mori-Tanaka scheme
==================
"""

# %%

import numpy as np
import matplotlib.pyplot as plt
plt.rcParams['font.size']=14
plt.rcParams['font.family']='sans-serif'
plt.rcParams['font.sans-serif']=['Arial', 'DejaVu Sans'] # use Arial if installed, otherwise DejaVu Sans without warning
plt.rcParams['axes.labelpad'] = 10.0
plt.rcParams["figure.figsize"] = (6,6)


# %%


import rockphypy # import the module
from rockphypy import EM

# %%
# The Mori-Tanaka (MT) scheme (Mori and Tanaka, 1973) is one of the few inclusion-based effective medium models that give explicit, closed-form expressions for the effective moduli. Like the self-consistent (SC) and differential effective medium (DEM) models, it starts from the solution for a single ellipsoidal inclusion in an infinite matrix. The difference is how the interaction between inclusions is approximated: in MT, each inclusion is treated as an isolated inclusion in the matrix, but the strain it feels is the average strain in the matrix instead of the applied strain. The matrix is therefore a real, connected phase, e.g. a pore-filling cement surrounding the grains.
#
# For a statistically isotropic composite made of a matrix (phase :math:`m`, volume fraction :math:`x_m`) and :math:`N` phases of randomly oriented inclusions with volume fractions :math:`x_i`, where :math:`x_m+\sum_{i=1}^{N} x_i=1`, the MT estimates of the effective bulk and shear moduli are (Mavko et al., 2020)
#
# .. math::
#       K_{MT}=K_m+\frac{\sum_{i=1}^{N} x_i\left(K_i-K_m\right) P^{mi}}{x_m+\sum_{i=1}^{N} x_i P^{mi}}
#
# .. math::
#       G_{MT}=G_m+\frac{\sum_{i=1}^{N} x_i\left(G_i-G_m\right) Q^{mi}}{x_m+\sum_{i=1}^{N} x_i Q^{mi}}
#
# where :math:`P^{mi}` and :math:`Q^{mi}` are the volumetric and deviatoric strain concentration factors of a single inclusion of phase :math:`i` in the matrix (Berryman, 1980). They depend on the aspect ratio of the inclusion and are computed with ``EM.PQ_vectorize``. For spherical inclusions,
#
# .. math::
#       P^{mi}=\frac{K_m+\frac{4}{3}G_m}{K_i+\frac{4}{3}G_m}, \quad Q^{mi}=\frac{G_m+\zeta_m}{G_i+\zeta_m}, \quad \zeta_m=\frac{G_m}{6}\frac{9K_m+8G_m}{K_m+2G_m}
#
# Berryman's SC model uses the same factors, but evaluates them with the unknown effective moduli as the background, so the SC equations have to be solved iteratively. MT evaluates them with the known matrix moduli, so the result is explicit. Note that only the inclusion phases need an aspect ratio, the matrix does not.
#
# Relationship between Mori-Tanaka and Hashin-Shtrikman bounds
# ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
#
# For a two-phase composite with one inclusion phase :math:`i`, the MT bulk modulus can be written as
#
# .. math::
#       K_{MT}=K_m+\frac{x_i\left(K_i-K_m\right) P^{mi}}{x_m+x_i P^{mi}}=K_m+\frac{x_i}{\left(K_i-K_m\right)^{-1}\left(x_i+x_m / P^{mi}\right)}
#
# For spherical inclusions,
#
# .. math::
#       x_i+\frac{x_m}{P^{mi}}=x_i+x_m\frac{K_i+\frac{4}{3}G_m}{K_m+\frac{4}{3}G_m}=1+x_m\frac{K_i-K_m}{K_m+\frac{4}{3}G_m}
#
# so that
#
# .. math::
#       K_{MT}=K_m+\frac{x_i}{\left(K_i-K_m\right)^{-1}+x_m\left(K_m+\frac{4}{3}G_m\right)^{-1}}
#
# In the same way, using :math:`\left(G_m+\zeta_m\right)^{-1}=\frac{2\left(K_m+2G_m\right)}{5G_m\left(K_m+\frac{4}{3}G_m\right)}`,
#
# .. math::
#       G_{MT}=G_m+\frac{x_i}{\left(G_i-G_m\right)^{-1}+\frac{2x_m\left(K_m+2G_m\right)}{5G_m\left(K_m+\frac{4}{3}G_m\right)}}
#
# These are the Hashin-Shtrikman (HS) expressions with the matrix as the reference phase. Therefore, soft spherical inclusions in a stiff matrix give the upper HS bound, and stiff spherical inclusions in a soft matrix give the lower HS bound (Weng, 1984).
#
# For very flat, disk-shaped inclusions, :math:`P^{mi}=\left(K_m+\frac{4}{3}G_i\right)/\left(K_i+\frac{4}{3}G_i\right)` and :math:`Q^{mi}=\left(G_m+\zeta_i\right)/\left(G_i+\zeta_i\right)`, and the same steps give the HS expressions with the inclusion as the reference phase: soft disks give the lower bound and stiff disks give the upper bound (Norris, 1985). For randomly oriented spheroids of any other aspect ratio, the two-phase MT estimates lie between the HS bounds (Benveniste, 1987). For more than two phases, the MT estimates can fall outside the HS bounds for some inclusion shapes.
#
# Example 1: spherical inclusions
# ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
#
# We take a stiff phase (quartz) and a soft phase, and compute the HS bounds and the MT estimates over the whole range of volume fractions. Each phase is used once as the matrix and once as the inclusion. ``EM.Mori_Tanaka`` accepts a 2d array of volume fractions with one row per composite, so no loop is needed.
#

# %%


K1, G1 = 37, 44  # stiff phase, quartz
K2, G2 = 5, 3    # soft phase
f = np.linspace(0, 1, 101)  # volume fraction of the stiff phase

# HS bounds
K_UHS, G_UHS = EM.HS(f, K1, K2, G1, G2, bound='upper')
K_LHS, G_LHS = EM.HS(f, K1, K2, G1, G2, bound='lower')

# MT, soft spheres in a stiff matrix: the matrix is phase 1, the inclusion fraction is 1-f
K_MT_soft, G_MT_soft = EM.Mori_Tanaka(K1, G1, [K2], [G2], (1-f)[:, None], [1])
# MT, stiff spheres in a soft matrix: the matrix is phase 2, the inclusion fraction is f
K_MT_stiff, G_MT_stiff = EM.Mori_Tanaka(K2, G2, [K1], [G1], f[:, None], [1])


# %%


fig, ax = plt.subplots(1, 2, figsize=(13, 6))
for i, (M_UHS, M_LHS, M_soft, M_stiff, name) in enumerate([(K_UHS, K_LHS, K_MT_soft, K_MT_stiff, 'K'),
                                                           (G_UHS, G_LHS, G_MT_soft, G_MT_stiff, 'G')]):
    ax[i].plot(f, M_UHS, '-k', lw=3, label='HS bounds')
    ax[i].plot(f, M_LHS, '-k', lw=3)
    ax[i].plot(f, M_soft, '--', color='#257de0', lw=2.5, label='MT, soft spheres in stiff matrix')
    ax[i].plot(f, M_stiff, '--', color='#f47230', lw=2.5, label='MT, stiff spheres in soft matrix')
    ax[i].set_xlabel('Volume fraction of stiff phase')
    ax[i].set_ylabel(name + ' (GPa)')
    ax[i].set_xlim(0, 1)
    ax[i].set_ylim(0, None)
ax[0].legend(loc='upper left', fontsize=12)
plt.tight_layout()


# %%
# The MT estimates fall exactly on the HS bounds: on the upper bound when the stiff phase is the matrix, and on the lower bound when the soft phase is the matrix. For spherical inclusions, choosing which phase is the matrix is the same as choosing which HS bound to use.
#
# Example 2: effect of inclusion shape
# ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
#
# Now we keep the same two phases and change the aspect ratio of the inclusions from spheres (aspect ratio 1) to very flat disks (aspect ratio 0.001).
#

# %%


Alpha = [1, 0.3, 0.1, 0.03, 0.001]  # aspect ratios of the inclusions
colors = ['#84b9f3', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']  # light to dark: spheres to disks

def plot_MT_shape(title, Km, Gm, Ki, Gi, x):
    """plot MT estimates for different aspect ratios together with the HS bounds"""
    fig, ax = plt.subplots(1, 2, figsize=(13, 6))
    fig.suptitle(title)
    for alpha, c in zip(Alpha, colors):
        K_MT, G_MT = EM.Mori_Tanaka(Km, Gm, [Ki], [Gi], x[:, None], [alpha])
        ax[0].plot(f, K_MT, '--', color=c, lw=2.5, label=r'MT, $\alpha$ = {}'.format(alpha))
        ax[1].plot(f, G_MT, '--', color=c, lw=2.5)
    for i, (M_UHS, M_LHS, name) in enumerate([(K_UHS, K_LHS, 'K'), (G_UHS, G_LHS, 'G')]):
        ax[i].plot(f, M_UHS, '-k', lw=3, zorder=0, label='HS bounds' if i == 0 else None)
        ax[i].plot(f, M_LHS, '-k', lw=3, zorder=0)
        ax[i].set_xlabel('Volume fraction of stiff phase')
        ax[i].set_ylabel(name + ' (GPa)')
        ax[i].set_xlim(0, 1)
        ax[i].set_ylim(0, None)
    ax[0].legend(loc='upper left', fontsize=12)
    plt.tight_layout()

# %%
# Soft inclusions in a stiff matrix: the matrix is the stiff phase, the inclusion fraction is :math:`1-f`

plot_MT_shape('Soft inclusions in stiff matrix', K1, G1, K2, G2, 1-f)

# %%
# Spheres give the upper HS bound. As the inclusions become flatter, the MT estimates move down, and the disks (:math:`\alpha` = 0.001) almost coincide with the lower HS bound.
#
# Stiff inclusions in a soft matrix: the matrix is the soft phase, the inclusion fraction is :math:`f`

plot_MT_shape('Stiff inclusions in soft matrix', K2, G2, K1, G1, f)

# %%
# Here it is the opposite: spheres give the lower bound and disks give the upper bound. For all aspect ratios, the two-phase MT estimates stay within the HS bounds.
#
# This limit requires inclusions with a nonzero shear modulus. For dry or fluid-filled cracks, :math:`P^{mi}` and :math:`Q^{mi}` grow without limit as the aspect ratio goes to zero, and a very small crack fraction already softens the rock strongly.
#
# See also :ref:`sphx_glr_getting_started_14_Mori_Tanaka_scheme.py` for the modified MT scheme, in which the volume fraction of the matrix is set to zero.
#
# **Reference**
#
# - Benveniste, Y., 1987. A new approach to the application of Mori-Tanaka's theory in composite materials. Mechanics of Materials, 6(2), pp.147-157.
# - Berryman, J.G., 1980. Long-wavelength propagation in composite elastic media II. Ellipsoidal inclusions. The Journal of the Acoustical Society of America, 68(6), pp.1820-1831.
# - Mavko, G., Mukerji, T. and Dvorkin, J., 2020. The Rock Physics Handbook. Cambridge University Press.
# - Mori, T. and Tanaka, K., 1973. Average stress in matrix and average elastic energy of materials with misfitting inclusions. Acta Metallurgica, 21(5), pp.571-574.
# - Norris, A.N., 1985. A differential scheme for the effective moduli of composites. Mechanics of Materials, 4(1), pp.1-16.
# - Weng, G.J., 1984. Some elastic properties of reinforced solids, with special reference to isotropic ones containing spherical inclusions. International Journal of Engineering Science, 22(7), pp.845-856.
#
