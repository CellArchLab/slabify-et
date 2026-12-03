import argparse
import sys

import mrcfile
import numpy as np

from slabify import slabify
from slabify.utils import measure_thickness


def parse_args() -> argparse.Namespace:
    """
    Parses command-line arguments for the lamella boundary mask generator.

    Returns
    -------
        argparse.Namespace: Parsed command-line arguments.
    """
    parser = argparse.ArgumentParser(
        description="Lamella boundary mask generator.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    general_opts = parser.add_argument_group(title="General options")
    general_opts.add_argument(
        "-i",
        "--input",
        type=str,
        help="Path to input tomogram in MRC format.",
        required=True,
    )
    general_opts.add_argument(
        "-o",
        "--output",
        type=str,
        help="Path to output mask in MRC format.",
        required=True,
    )
    general_opts.add_argument(
        "--output-masked",
        "--output_masked",
        type=str,
        help="Path to output masked volume in MRC format.",
    )
    general_opts.add_argument(
        "--border", type=int, default=0, help="Voxels to exclude from the border in XY."
    )
    general_opts.add_argument(
        "--offset",
        type=int,
        default=0,
        help="Voxels to offset from the border along Z, i.e. to make a thicker (positive value) or thinner (negative value) slab mask.",
    )
    general_opts.add_argument(
        "--angpix", type=float, help="Pixel size (in Angstroms) for output mask."
    )
    general_opts.add_argument(
        "--measure",
        default=False,
        action="store_true",
        help="Measure thickness of the lamella slab mask at the center of the tomogram.",
    )

    manual_opts = parser.add_argument_group(
        title="Manual masking options (using model with points to define the boundary)"
    )
    manual_opts.add_argument(
        "--points",
        type=str,
        help="Path to IMOD model containing boundary control points. Both .mod and .txt formats are accepted, but if a .mod file is supplied, IMOD is expected to be present in your $PATH.",
    )

    auto_opts = parser.add_argument_group(
        title="Automatic masking options (using local analysis of variance)"
    )
    auto_opts.add_argument(
        "--n-samples",
        "--n_samples",
        type=int,
        default=50000,
        help="Number of points to sample at random within the tomogram.",
    )
    auto_opts.add_argument(
        "--boxsize",
        type=int,
        default=24,
        help="Box size (in pixels) to analyze variance around each sampled point.",
    )
    auto_opts.add_argument(
        "--z-min",
        "--z_min",
        type=int,
        default=1,
        help="Minimum Z slice to consider in variance analysis, starting from 1. If not specified, will use the first slice.",
    )
    auto_opts.add_argument(
        "--z-max",
        "--z_max",
        type=int,
        default=None,
        help="Maximum Z slice to consider in variance analysis. If not specified, will use the last slice.",
    )
    auto_opts.add_argument(
        "--simple",
        default=False,
        action="store_true",
        help="Fit a single plane through the center of the lamella and assume fixed lamella thickness.",
    )
    auto_opts.add_argument(
        "--thickness",
        type=int,
        help="Total lamella thickness (in pixels) when doing simple automatic boundary masking. By default the program will use half the tomogram size in Z.",
    )
    auto_opts.add_argument(
        "-p","--percentile","--var-percentile",
        type=float,
        default=95,
        help="Percentile of highest variance locations to select for fitting.",
    )
    auto_opts.add_argument(
        "--percentile-thresholds",
        nargs=4,
        type=float,
        default=(10, 20, 80, 90),
        help="Percentile thresholds for defining the thresholds for above and below points.",
    )
    auto_opts.add_argument(
        "-r","--regularization",
        type=float,
        default=0.5,
        help="Regularization factor, between 0.0 and 1.0. A value of 0.0 means no regularization, top and bottom planes are fully independent. A value of 1.0 means top and bottom planes are identical to the central plane of the lamella except for the Z offset.",
    )
    auto_opts.add_argument("--seed", type=int, default=4056, help="Random seed.")
    auto_opts.add_argument(
        "--verbose",
        default=False,
        action="store_true",
        help="Print verbose output during plane fitting.",
    )
    auto_opts.add_argument(
        "--write-points",
        default=False,
        action="store_true",
        help="Write the sampled points to a file.",
    )
    auto_opts.add_argument(
        "--points-file",
        type=str,
        default="slabify_points.txt",
        help="Path to the file where sampled points will be written.",
    )

    if len(sys.argv) == 1:
        parser.print_help(sys.stderr)
        sys.exit(1)

    return parser.parse_args()


def main():
    """Main function to generate the lamella boundary mask based on the parsed arguments."""
    args = parse_args()
    input = args.input
    output = args.output
    output_masked = args.output_masked
    points = args.points
    border = args.border
    offset = args.offset
    n_samples = args.n_samples
    boxsize = args.boxsize
    z_min = args.z_min
    z_max = args.z_max
    simple = args.simple
    measure = args.measure
    thickness = args.thickness
    var_percentile = args.percentile
    percentile_thresholds = args.percentile_thresholds
    r = args.regularization
    seed = args.seed
    angpix = args.angpix
    verbose = args.verbose
    write_points = args.write_points
    points_file = args.points_file

    if r < 0.0 or r > 1.0:
        raise ValueError(
            f"Regularization factor r must be between 0.0 and 1.0, but got {r}."
        )

    inmrc = mrcfile.open(input, permissive=True)
    tomo = np.array(inmrc.data)

    bmask = slabify(
        tomo=tomo,
        points=points,
        border=border,
        offset=offset,
        n_samples=n_samples,
        boxsize=boxsize,
        z_min=z_min,
        z_max=z_max,
        simple=simple,
        thickness=thickness,
        var_percentile=var_percentile,
        percentile_thresholds=percentile_thresholds,
        r=r,
        seed=seed,
        verbose=verbose,
        write_points=write_points,
        points_file=points_file
    )

    if not angpix:
        print(
            f"Warning: --angpix was not provided. Using the pixel size from the input tomogram's header: {inmrc.voxel_size.x:.3f}"
        )
        angpix = inmrc.voxel_size.x

    if measure:
        measure_thickness(mask=bmask, z_offset=offset, angpix=angpix, verbose=True)

    # Save output mask:
    with mrcfile.new(output, overwrite=True) as outmrc:
        outmrc.set_data(bmask)
        outmrc.voxel_size = angpix

    if output_masked:
        # Save output masked volume:
        with mrcfile.new(output_masked, overwrite=True) as outmrc:
            outmrc.set_data(tomo * bmask)
            outmrc.voxel_size = angpix
