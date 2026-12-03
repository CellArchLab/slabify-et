import numpy as np
from sklearn.linear_model import RANSACRegressor

from slabify.utils import (
    distance_of_points_to_plane,
    make_boundary_mask,
    plane_equation_Z_from_XY,
    sample_points,
    variance_at_points,
)


def create_boundary_mask_auto(
    tomo: np.ndarray,
    N: int = 50000,
    boxsize: int = 32,
    z_min: int = 1,
    z_max: int = None,
    z_offset: float = 0.0,
    simple: bool = False,
    thickness: int = None,
    var_percentile: float = 95,
    percentile_thresholds: tuple = (10, 20, 80, 90),
    r: float = 0.0,
    seed: int = 42,
    verbose: bool = False,
    write_points: bool = False,
    points_file: str = "slabify_points.txt",
) -> np.ndarray:
    """
    Automatically create a slab (boundary) mask by fitting one or two planes to enclose the points with high variance.

    Args:
        tomo (np.ndarray): The tomogram array.
        N (int, optional): Number of points to sample. Defaults to 50000.
        boxsize (int, optional): Box size in pixels to analyze variance around each sampled point. Defaults to 32.
        z_min (int, optional): Minimum Z slice to sample, starting from 1. Defaults to 1.
        z_max (int, optional): Maximum Z slice to sample. Defaults to None, which corresponds to the highest slice.
        z_offset (float, optional): Offset in the Z direction for the mask. Defaults to 0.0.
        simple (bool, optional): Whether to use the simple masking method (single plane). Defaults to False.
        thickness (int, optional): Total thickness of the lamella in pixels (used in simple mode). Defaults to None.
        iterations (int, optional): Number of iterations for plane fitting. Defaults to 3.
        var_percentile (float, optional): Percentile of highest variance locations to use for fitting. Defaults to 95.
        percentile_thresholds (tuple, optional): Percentiles for defining the thresholds for above and below points. Defaults to (10, 20, 80, 90).
        r (float, optional): Regularization factor, between 0.0 and 1.0. A value of 0.0 means no regularization, top and bottom planes are fully independent. A value of 1.0 means top and bottom planes are identical to the central plane, except for the Z offset. Defaults to 0.0.
        seed (int, optional): Random seed for reproducibility. Defaults to 42.
        verbose (bool, optional): Whether to print verbose output (number of points at each iteration). Defaults to False.
        write_points (bool, optional): Whether to write the sampled points to a file. Defaults to False.
        points_file (str, optional): Path to the file where sampled points will be written. Defaults to "slabify_points.txt".
    Returns
    -------
        mask (np.ndarray): Binary mask representing the lamella slab.
    """
    dims = tomo.shape
    # Sample N points at random:
    Z_rand, Y_rand, X_rand = sample_points(
        mask_size=dims, N=N, boxsize=boxsize, z_min=z_min, z_max=z_max, seed=seed
    )
    # Calculate the variance around each point:
    variances = variance_at_points(
        tomo=tomo, Z=Z_rand, Y=Y_rand, X=X_rand, N=N, boxsize=boxsize
    )

    variance_thr = np.percentile(variances, var_percentile)
    idx = variances[:] > variance_thr
    idx = idx.squeeze()
    if verbose:
        print(f"Number of points above threshold: {np.sum(idx)}")
    # We now threshold to only work with variances and coordinates for points above the threshold:
    # Hopefully this represents points with "interesting" density, i.e. within the lamella:
    variances = variances[idx]
    Z_rand, Y_rand, X_rand = Z_rand[idx], Y_rand[idx], X_rand[idx]

    # Robust linear fit using RANSAC:
    fit = RANSACRegressor()
    fit.fit(np.transpose([X_rand, Y_rand]), Z_rand)
    n_central = np.array([fit.estimator_.coef_[0], fit.estimator_.coef_[1], -1])
    p_central = np.array([0, 0, fit.estimator_.intercept_])
    n_top = n_bottom = np.zeros(n_central.shape)  # Initialize
    p_top = p_bottom = np.zeros(p_central.shape)  # Initialize

    X, Y = np.meshgrid(np.arange(dims[2]), np.arange(dims[1]))

    if simple:
        # Fit a single plane through the ~center of the lamella slab:
        if not thickness:
            thickness = float(dims[0]) / 2
        half_thickness = thickness / 2
        # The top and bottom planes are now defined
        Z_top = plane_equation_Z_from_XY(
            X=X, Y=Y, n=n_central, p=p_central, z_offset=half_thickness + z_offset
        )
        Z_bottom = plane_equation_Z_from_XY(
            X=X, Y=Y, n=n_central, p=p_central, z_offset=-half_thickness - z_offset
        )

    else:
        # Fit two planes to the high-variance points: one for the top and one for the bottom.

        D = distance_of_points_to_plane(x=X_rand, y=Y_rand, z=Z_rand, n=n_central, p=p_central)

        # 'above' and 'below' definitions must be inverted because of internal coordinate conventions:

        above_thr_max = np.percentile(D, percentile_thresholds[1])
        above_thr_min = np.percentile(D, percentile_thresholds[0])
        below_thr_min = np.percentile(D, percentile_thresholds[2])
        below_thr_max = np.percentile(D, percentile_thresholds[3])

        # above = D < above_thr
        # below = D > below_thr

        above = np.logical_and(D < above_thr_max, D > above_thr_min)
        below = np.logical_and(D > below_thr_min, D < below_thr_max)

        n_above = np.sum(above)
        n_below = np.sum(below)
        print(
            f"{n_above} points above, {n_below} points below the plane."
        )

        if write_points:
            l = np.zeros((X_rand.shape[0],), dtype=int)
            l[above] = 1
            l[below] = 2
            A = np.array([X_rand, Y_rand, Z_rand, variances, D, l])
            fmt = "%d", "%d", "%d", "%.3f", "%.3f", "%d"
            np.savetxt(points_file, A.T, fmt=fmt, delimiter="\t", header="# X  Y   Z   variance    distance    label: 0=none, 1=top, 2=bottom")

        X_above, Y_above, Z_above = X_rand[above], Y_rand[above], Z_rand[above]
        X_below, Y_below, Z_below = X_rand[below], Y_rand[below], Z_rand[below]

        fit_top = RANSACRegressor()
        fit_top.fit(np.transpose([X_above, Y_above]), Z_above)
        fit_bottom = RANSACRegressor()
        fit_bottom.fit(np.transpose([X_below, Y_below]), Z_below)
        n_top = np.array(
            [fit_top.estimator_.coef_[0], fit_top.estimator_.coef_[1], -1]
        )
        p_top = np.array([0, 0, fit_top.estimator_.intercept_])
        n_bottom = np.array(
            [fit_bottom.estimator_.coef_[0], fit_bottom.estimator_.coef_[1], -1]
        )
        p_bottom = np.array([0, 0, fit_bottom.estimator_.intercept_])

        # Regularization: make the top and bottom planes more similar to the central plane:
        n_top = (1.0 - r) * n_top + r * n_central
        n_bottom = (1.0 - r) * n_bottom + r * n_central
        Z_top = plane_equation_Z_from_XY(
                            X=X, Y=Y, n=n_top, p=p_top, z_offset=+z_offset
                        )
        Z_bottom = plane_equation_Z_from_XY(
                            X=X, Y=Y, n=n_bottom, p=p_bottom, z_offset=-z_offset
                        )

        mask = make_boundary_mask(mask_size=dims, Z_top=Z_top, Z_bottom=Z_bottom)

    return mask
