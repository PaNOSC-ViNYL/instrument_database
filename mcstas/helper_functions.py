import re
from scipy.stats import norm
import copy

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

from matplotlib.axes import Axes
from matplotlib.image import AxesImage
from matplotlib.colors import LogNorm
from matplotlib.widgets import Slider

from .psd_tof import PSD_TOF

class PlotHelper:
    """Class helper for comparison plots of two datasets for one 2D detector"""

    class stat:
        """structure containing the stat info"""

        mean = None
        std = None

    @property
    def pixels(self):
        return self.__pixel_size

    def set_pixel_size(self, x, y):
        print("Setting: ", x, y)
        self.__pixel_size[0] = float(x)
        self.__pixel_size[1] = float(y)
        print(self.__pixel_size)

    def set_limits(self, lims):
        if len(lims) == 2:
            self.__xmin = [lims[0]]
            self.__xmax = [lims[1]]
        elif len(lims) == 4:
            self.__xmin = [lims[0], lims[2]]
            self.__xmax = [lims[1], lims[3]]
        else:
            raise RuntimeError("limits should be list of 2 or 4 elements")

        x, wx = self.marginal(axis=1)
        y, wy = self.marginal(axis=0)
        self.__stats[1].mean, self.__stats[1].std = self.calc_stats(x, self.xbins(1))
        self.__stats[0].mean, self.__stats[0].std = self.calc_stats(y, self.xbins(0))

    def __init__(self, data, weights=None):
        """
        data: 2D numpy array
        """
        if data.ndim != 2:
            raise RuntimeError(f"wrong number of dimensions <{data.ndim}>")

        self.__scatter_plot_settings = {"s": 10}
        self.__errorbar_plot_settings = {"fmt": "o"}
        self.__data = None
        self.__weights = None
        self.__stats = None
        self.__pixel_size = [1, 1]
        self.__xmin = None

        self.__data = data
        if weights is None:
            self.__weights = np.ones(data.shape)

        # make 1D statistics
        x, wx = self.marginal(axis=1)
        y, wy = self.marginal(axis=0)

        self.__stats = [self.stat(), self.stat()]  # [x[mean,std], y[mean, std]]
        self.__stats[1].mean, self.__stats[1].std = self.calc_stats(x, self.xbins(1))
        self.__stats[0].mean, self.__stats[0].std = self.calc_stats(y, self.xbins(0))
        self.__norm = np.sum(self.__data)

    @property
    def norm(self):
        return self.__norm

    @property
    def stats(self):
        return self.__stats

    def calc_stats(self, hist, bins=None):
        """Calculate mean and standard deviation for a numpy array representing the entries for an evenly binned histogram"""
        if bins is None:
            bins = np.arange(0, hist.shape[0])
        bin_values = hist

        sumw = np.sum(bin_values)
        if sumw != 0:
            sumwx = np.sum(bins * bin_values)
            sumwx2 = np.sum(np.square(bins) * bin_values)
            m = sumwx / sumw
            std = sumwx2 / sumw - m * m
        else:
            m = 0
            std = 0
        return (m, np.sqrt(std))

    def marginal(self, axis):
        """currently implemented only for the 2D case, not generalized
        axis: axis to marginalize, i.e. axis desappearing
        """
        x = np.sum(self.__data, axis=axis)
        w = np.sqrt(np.sum(np.square(self.__weights), axis=axis))
        return x, w

    def limits(self, nsigma, axis):
        return (
            self.__stats[axis].mean - self.__stats[axis].std * nsigma,
            self.__stats[axis].mean + self.__stats[axis].std * nsigma,
        )

    def xbins(self, axis):
        x = None
        if self.__xmin is not None:
            x = np.linspace(
                self.__xmin[axis], self.__xmax[axis], self.__data.shape[axis]
            )
        else:
            x = np.arange(
                0,
                self.__data.shape[axis] * self.__pixel_size[axis],
                self.__pixel_size[axis],
            )
        return x

    def plot_marginal(self, ax, axis, isData, label=None, plotGauss=False, norm=False):
        if axis not in [0, 1]:
            raise RuntimeError("plot_marginal: axis should be 0 or 1")

        y, w = self.marginal(axis)
        if y.sum() == 0:
            ax.plot(np.NaN, np.NaN, "-", color="none", label=label)
            return
        x = None
        if self.__xmin is not None:
            x = np.linspace(self.__xmin[axis], self.__xmax[axis], y.shape[0])
        else:
            x = np.arange(
                0, y.shape[0] * self.__pixel_size[axis], self.__pixel_size[axis]
            )
        yerr = np.sqrt(y)
        if norm:
            norm = y.sum()
        else:
            norm = 1

        l = None
        if isData is True:
            dx = x[1] - x[0]
            xedges = np.append(x - dx / 2, x[-1] + dx / 2)
            l = ax.stairs(y / norm, xedges, fill=True)
        else:
            l = ax.errorbar(
                x,
                y / norm,
                yerr=yerr / norm,
                label=label,
                **self.__errorbar_plot_settings,
            )
        # ax.set_xlim(np.array(self.limits(3, axis)) * self.__pixel_size[axis])

        if plotGauss:
            x = np.linspace(0, y.shape[0], y.shape[0] * 10)
            g = norm.pdf(x, self.stats[axis].mean, self.stats[axis].std) * y.sum()
            print(x, y)
            print(y.max(), self.stats[axis].mean, self.stats[axis].std)
            ax.plot(x, g)

        return l

    def legend_options_marginal(self):
        return {"bbox_to_anchor": (0, 1.15), "loc": "upper center"}

    def plot_2D(self, ax, axis, label=None, norm=None):
        settings = {
            "cmap": "hsv",
            "origin": "lower",
            "extent": [
                self.__xmin[0],
                self.__xmax[0],
                self.__xmin[1],
                self.__xmax[1],
                # self.__pixel_size[0] * self.__data.shape[0],
                # 0, self.__pixel_size[1] * self.__data.shape[1],
            ],
        }
        print(
            self.__pixel_size,
            self.__data.shape,
        )
        if norm is not None:
            l = ax.imshow(self.__data.T / norm, vmin=0, vmax=1, **settings)
        else:
            l = ax.imshow(self.__data.T, **settings)
        return l


class ComparePlots:
    def __init__(self, ph1, ph2, legend1, legend2):
        """ph1 and ph2: dict("name": PlotHelper)"""
        self._ph1 = ph1
        self._ph2 = ph2
        self._legend1 = legend1
        self._legend2 = legend2

    def plot_2Ds(self, fig2D, plot_positions, axs, colorbar_position: str):
        norm_ph1 = 0
        norm_ph2 = 0

        for d in plot_positions:
            norm_ph1 = norm_ph1 + self._ph1[d].norm
            if self._ph2 is not None and len(self._ph2) > 0:
                norm_ph2 = norm_ph2 + self._ph2[d].norm

        imgs1 = []
        imgs2 = []

        for d in plot_positions:
            ax_sim = axs[plot_positions[d] + "_sim"]
            imgs1.append(self._ph1[d].plot_2D(ax_sim, self._legend1))
            if self._ph2 is not None and len(self._ph2) > 0:
                ax_data = axs[plot_positions[d] + "_data"]
                imgs2.append(self._ph2[d].plot_2D(ax_data, self._legend1))

        from matplotlib import colors

        vmin = 0
        vmax1 = max(image.get_array().max() for image in imgs1)
        norm1 = colors.Normalize(vmin=vmin, vmax=vmax1)
        vmax2 = 0
        if len(imgs2) > 0:
            vmax2 = max(image.get_array().max() for image in imgs2)
            norm2 = colors.Normalize(vmin=vmin, vmax=vmax2)

        for im in imgs1:
            im.set_norm(norm1)
        for im in imgs2:
            im.set_norm(norm2)

        fig2D.colorbar(
            imgs1[0], ax=axs[colorbar_position + "_sim"], orientation="vertical"
        )
        if len(imgs2) > 0:
            fig2D.colorbar(
                imgs2[0], ax=axs[colorbar_position + "_data"], orientation="vertical"
            )
        # print(a.stats)
        # print(a.limits_x(4))
        # axs["x"].set_xlim(a.mean_y - a.std_y * 4, a.mean_y + a.std_y * 4)

    def plot_marginals(self, plot_positions, axs):
        """plot_positions = dict("detactor_name": "position")
        e.g. plot_positions = {"detector_left": "l", "detector_central": "c", "detector_right": "r"}
        axs = fig1D.subplot_mosaic(
        \"\"\"
        lcr
        LCR
        \"\"\",
        # set the height ratios between the rows
        # height_ratios=[1, 1],
        # set the width ratios between the columns
        # width_ratios=[1, 2, 1],
        )
        """

        for d in plot_positions:
            ax_x = axs[plot_positions[d] + "x"]
            ax_y = axs[plot_positions[d] + "y"]
            self._ph1[d].plot_marginal(ax_x, 0, False, label=self._legend1, norm=True)
            self._ph1[d].plot_marginal(ax_y, 1, False, label=self._legend1, norm=True)
            if self._ph2 is not None and len(self._ph2) > 0:
                self._ph2[d].plot_marginal(
                    ax_x, 0, True, label=self._legend2, norm=True
                )
                self._ph2[d].plot_marginal(
                    ax_y, 1, True, label=self._legend2, norm=True
                )

            box = ax_x.get_position()
            # ax_x.set_position([box.x0, box.y0, box.width, box.height * 0.9])
            ax_x.legend(
                [self._legend1, self._legend2], **self._ph1[d].legend_options_marginal()
            )
            ax_y.legend(
                [self._legend1, self._legend2], **self._ph1[d].legend_options_marginal()
            )

            if self._ph2 is not None and len(self._ph2) > 0:
                ax_x.annotate(
                    "Mean x ({}): {:.2f}\nStd. dev.: {:.2f}\nMean x ({}): {:.2f}\nStd. dev.: {:.2f}".format(
                        self._legend1,
                        self._ph1[d].stats[0].mean,
                        self._ph1[d].stats[0].std,
                        self._legend2,
                        self._ph2[d].stats[0].mean,
                        self._ph2[d].stats[0].std,
                    ),
                    (0.5, 1.1),
                    xycoords="axes fraction",
                )
                ax_y.annotate(
                    "Mean y ({}): {:.2f}\nStd. dev.: {:.2f}\nMean y ({}): {:.2f}\nStd. dev.: {:.2f}".format(
                        self._legend1,
                        self._ph1[d].stats[1].mean,
                        self._ph1[d].stats[1].std,
                        self._legend2,
                        self._ph2[d].stats[1].mean,
                        self._ph2[d].stats[1].std,
                    ),
                    (0.5, 1.1),
                    xycoords="axes fraction",
                )
            else:
                ax_x.annotate(
                    "Mean x ({}): {:.2f}\nStd. dev.: {:.2f}".format(
                        self._legend1,
                        self._ph1[d].stats[0].mean,
                        self._ph1[d].stats[0].std,
                    ),
                    (0.5, 1.1),
                    xycoords="axes fraction",
                )
                ax_y.annotate(
                    "Mean y ({}): {:.2f}\nStd. dev.: {:.2f}".format(
                        self._legend1,
                        self._ph1[d].stats[1].mean,
                        self._ph1[d].stats[1].std,
                    ),
                    (0.5, 1.1),
                    xycoords="axes fraction",
                )


def stat(data):
    """This function calculates the mean and standard deviation of the values along x and y axes on 2D rectangular detectors.
    data   : numpy 2d array
    return : (mean_x, mean_y, std_x, std_y)

    McStasScript detector data should be transposed first
    """

    if len(data.shape) != 2:
        raise RuntimeError("wrong number of dimensions")

    def vv(data, axis):
        # array with the bin indexes
        x = np.array(range(0, data.T.shape[axis]))

        # cumulative weights along one axis
        w = np.sum(data, axis=axis)

        sumw = np.sum(w)
        if sumw != 0:
            sumwx = np.sum(x * w)
            sumwx2 = np.sum(x * x * w)
            m = sumwx / sumw
            std = sumwx2 / sumw - m * m
        else:
            m = 0
            std = 0
        return (m, np.sqrt(std))

    mx, stdx = vv(data, 0)
    my, stdy = vv(data, 1)

    return (mx, my, stdx, stdy)


def get_time_info(detector):
    path = Path(detector.get_data_location() + "/detector_000.dat")

    with open(path, "r") as f:
        output = f.read()

    match = re.search(r"#\s*Param:\s*tdelay\s*=\s*([0-9.eE+-]+)", output)
    tdelay = float(match.group(1))

    match = re.search(r"#\s*Param:\s*twidth\s*=\s*([0-9.eE+-]+)", output)
    twidth = float(match.group(1))

    return tdelay, twidth


def _save_fig(fig: plt.Figure, path: Path | str):
    """
    Save the figure.
    """
    if not isinstance(path, (Path, str)):
        raise TypeError(f"Expected type pathlib.Path or str, received '{type(path)}'.")

    fig.savefig(path, dpi=200, bbox_inches="tight")
    print(f"Figure saved: {Path(path).resolve()}")


def _set_fig_log_scale(fig: plt.Figure) -> plt.Figure:
    """Apply logarithmic color scaling to all image plots in a figure."""
    cmap_bad = "black"

    for ax in fig.axes:
        for im in ax.images:
            data = np.ma.masked_less_equal(im.get_array(), 0)
            positive = data.compressed()

            if positive.size == 0:
                raise ValueError("Image contains no positive values.")

            im.set_data(data)
            im.set_norm(LogNorm(
                vmin=positive.min(),
                vmax=positive.max(),
            ))

            cmap = im.get_cmap().copy()
            cmap.set_bad(cmap_bad)
            im.set_cmap(cmap)

    return fig

def _set_colobar(fig: plt.Figure, im: AxesImage, ax: Axes):
    """
    Colorbar in a separate inset axis
    """
    cax = ax.inset_axes([1.02, 0, 0.04, 1])
    fig.colorbar(im, cax=cax)


def _get_monitor_data(monitor: dict):
    """
    Extract the intensity, error and ncount arrays.
    """
    intensity = monitor["Intensity"]
    error = monitor["Error"]
    ncount = monitor["Ncount"]

    if not (intensity.shape == error.shape == ncount.shape):
        raise ValueError("Intensity, Error and Ncount must have the same shape.")

    return intensity, error, ncount


def _finalize_figure(
    fig: plt.Figure,
    *,
    show: bool,
    save: Path | str | None,
    log_scale: bool,
) -> plt.Figure:

    if log_scale:
        _set_fig_log_scale(fig)

    if save is not None:
        _save_fig(fig, save)

    if show:
        plt.show()

    return fig


def _calculate_statistics(
    data: np.ndarray,
    coordinates: np.ndarray,
) -> tuple[float, float]:
    """
    Calculate intensity-weighted mean and standard deviation.
    """
    weights = np.abs(data)
    total = np.sum(weights)

    if total == 0:
        return np.nan, np.nan

    mean = np.sum(coordinates * weights) / total
    std = np.sqrt(np.sum(weights * (coordinates - mean)**2) / total)

    return mean, std

def _normalize_intensity(i, e):
    """
    Normalize intensity and propagate normalization uncertainty
    """
    total = np.sum(e)

    if total <= 0:
        raise ValueError("Total integrated intensity must be positive.")

    p = e / total
    variance = e**2
    total_variance = np.sum(variance)

    normalized_variance = (
        (1 - p)**2 * variance
        + p**2 * (total_variance - variance)
    ) / total**2

    return p, np.sqrt(normalized_variance)


def _plot_1d_distribution(
    ax: plt.Axes,
    data: np.ndarray,
    error: np.ndarray,
    bins: np.ndarray,
    *,
    log_scale: bool,
    orientation: str = "horizontal",
) -> None:
    """
    Plot a 1D distribution with error bars and statistics.
    """
    if len(bins) > 1:
        bin_size = (bins[-1] - bins[0]) / (len(bins)-1)
    else:
        raise RuntimeError("Number of bins must be strictly greater than 1.")

    mean, std = _calculate_statistics(data, bins + bin_size / 2)

    horizontal = orientation == "horizontal"

    ax.errorbar(
        bins + bin_size / 2 if horizontal else data,
        data if horizontal else bins + bin_size / 2,
        yerr=error if horizontal else None,
        xerr=None if horizontal else error,
        fmt=".",
        capsize=2,
        color="blue",
    )

    if horizontal:
        ax.axvline(mean, color="red", linestyle="--")
        ax.axvspan(mean - std, mean + std, color="red", alpha=0.15)
        if log_scale: ax.set_yscale("log")
    else:
        ax.axhline(mean, color="red", linestyle="--")
        ax.axhspan(mean - std, mean + std, color="red", alpha=0.15)
        if log_scale: ax.set_xscale("log")

    ax.text(
        0.98 if horizontal else 0.02,
        0.95,
        f"Mean = {mean:.2f}\nStd = {std:.2f}",
        transform=ax.transAxes,
        ha="right" if horizontal else "left",
        va="top",
        bbox=dict(facecolor="white", alpha=0.85),
    )

    ax.set(
        xlabel="Intensity" if not horizontal else "",
        ylabel="" if not horizontal else "Intensity",
    )

    ax.grid(alpha=0.3)

def _plot_1d_helper(
    ax,
    intensity: np.ndarray,
    error: np.ndarray,
    axis: int,
    axis_lim: tuple[float, float],
    log_scale: bool,
    orientation: str
):
    distribution = np.sum(intensity, axis=axis)
    error = np.sqrt(np.sum(error**2, axis=axis))

    lb, ub = axis_lim

    bins = np.linspace(lb, ub, len(distribution), endpoint=False)

    _plot_1d_distribution(
        ax,
        distribution,
        error,
        bins,
        log_scale=log_scale,
        orientation=orientation,
    )


def plot_2d_monitor(
    monitor: dict,
    *,
    show: bool = True,
    save: Path | str | None = None,
    log_scale: bool = False,
    marginals: bool = True,
) -> plt.Figure:
    """
    Fig from a McStasScript Monitor_nd 2D (x, y) monitor in 2D.

    In:
    - monitor: Monitor data, a dict with 3 entries: 'Intensity', 'Error', 'Ncount'.
    Each of them is a 2D Numpy array of shape (n_bins_x, n_bins_y).
    - show: Displays the figure if True.
    - save: Path to save the figure. Thie figure is not saved by default.
    - log_scale: Uses log scale if True.
    - marginals: Add x and y projections if True.

    Out:
    - fig: A Matplotlib figure
    """
    intensity, error, ncount = _get_monitor_data(monitor)
    ny, nx = intensity.shape

    fig, ax_2d = plt.subplots()
    ax_2d.set_xlabel("x")
    ax_2d.set_ylabel("y")

    # Main 2D plot
    im = ax_2d.imshow(
        np.fliplr(intensity),
        origin="lower",
        aspect="auto", # must be auto if the window is resized
        interpolation="nearest",
        cmap="inferno",
        extent=(nx, 0, 0, ny),
        vmin=np.nanmin(intensity),
        vmax=np.nanmax(intensity) if np.nanmax(intensity) > 0 else 1.0,
    )

    _set_colobar(fig, im, ax_2d)

    # 1D projections
    if marginals:
        gs = fig.add_gridspec(
            2, 2,
            width_ratios=[1, 4],
            height_ratios=[1, 4],
            wspace=0.05,
            hspace=0.05,
        )

        ax_2d.set_subplotspec(gs[1, 1])

        # Y distribution (left)
        ax_y = fig.add_subplot(gs[1, 0], sharey=ax_2d)
        ax_y.invert_xaxis()
        ax_y.tick_params(labelleft=False)

        _plot_1d_helper(
            ax_y,
            intensity,
            error,
            axis=1,
            axis_lim=(0, ny),
            log_scale=log_scale,
            orientation="vertical",
        )

        # X distribution (top)
        ax_x = fig.add_subplot(gs[0, 1], sharex=ax_2d)
        ax_x.tick_params(labelbottom=False)

        _plot_1d_helper(
            ax_x,
            intensity,
            error,
            axis=0,
            axis_lim=(0, nx),
            log_scale=log_scale,
            orientation="horizontal",
        )

    _finalize_figure(fig, show=show, save=save, log_scale=log_scale)

    return fig


def plot_tof(
    psd_tof: PSD_TOF,
    *,
    tdelay: float | None = None,
    twidth: float | None = None,
    ti: float | None = None,
    tf: float | None = None,
    show: bool = True,
    save: Path | str | None = None,
    log_scale: bool = False,
) -> plt.Figure:
    """
    Fig from a McStasScript Cyl_TOF detector (x, y, t) monitor summed over x and y.

    In:
    - psd_tof: PSD_TOF instance.
    - tdelay: Mcstas tdelay in s.
    - tdwidth: Mcstas twidth in s.
    - ti, tf: The time range is from ti to tf.
    - show: Displays the figure if True.
    - save: Path to save the figure. Thie figure is not saved by default.
    - log_scale: Uses log scale if True.

    Out:
    - fig: A Matplotlib figure
    """
    monitor = psd_tof.get_dict()
    intensity, error, ncount = _get_monitor_data(monitor)


    mask = tdelay is not None and twidth is not None

    # Sum over both spatial dimensions to get the TOF distribution
    intensity = np.sum(intensity, axis=(0,1))
    error = np.sqrt(np.sum(error**2, axis=(0,1)))

    bins = np.arange(0, intensity.shape[0])

    fig, ax = plt.subplots()

    _plot_1d_distribution(
        ax,
        intensity,
        error,
        bins,
        log_scale=None,
        orientation="horizontal",
    )

    if mask:
        ax.set_xlabel("Time s")
    else:
        ax.set_xlabel("TOF bin")

    ax.set_xlim(ti, tf)

    _finalize_figure(fig, show=show, save=save, log_scale=log_scale)

    return fig


def plot_multi_tof(
    psd_tofs: list[PSD_TOF],
    *,
    tdelay: list[float] | None = None,
    twidth: list[float] | None = None,
    ti: float | None = None,
    tf: float | None = None,
    show: bool = True,
    save: Path | str | None = None,
    log_scale: bool = False,
    norm: bool = False,
) -> plt.Figure:
    """
    Fig from a McStasScript Cyl_TOF detector (x, y, t) monitor summed over x and y.

    In:
    - psd_tofs: A list PSD_TOF instances.
    - tdelay: Mcstas tdelay in s for each PSD_TOF instance.
    - tdwidth: Mcstas twidth in s for each PSD_TOF instance.
    - ti, tf: The time range is from ti to tf.
    - show: Displays the figure if True.
    - save: Path to save the figure. Thie figure is not saved by default.
    - log_scale: Uses log scale if True.

    Out:
    - fig: A Matplotlib figure
    """
    fig, ax = plt.subplots()

    mask = tdelay is not None and twidth is not None

    for i, psd_tof in enumerate(psd_tofs):
        monitor = psd_tof.get_dict()
        intensity, error, ncount = _get_monitor_data(monitor)

        nt = intensity.shape[2]
        bins = np.arange(nt)

        # Sum over both spatial dimensions
        intensity = np.sum(intensity, axis=(0, 1))
        error = np.sqrt(np.sum(error**2, axis=(0, 1)))

        maxintensity = intensity.max()

        bins = np.arange(intensity.shape[0])

        ax.errorbar(
            bins*twidth[i]/nt + tdelay[i] if mask else bins,
            intensity if norm is False else intensity / maxintensity,
            yerr=error if norm is False else error / maxintensity,
            fmt="-",
            capsize=2,
            label=psd_tof.label if hasattr(psd_tof, "label") else None,
        )

    ax.set_ylabel("Intensity")

    if mask:
        ax.set_xlabel("Time s")
    else:
        ax.set_xlabel("TOF bin")

    ax.set_xlim(ti, tf)

    if any(hasattr(psd_tof, "label") for psd_tof in psd_tofs):
        ax.legend()

    _finalize_figure(fig, show=show, save=save, log_scale=log_scale)

    return fig


def plot_tof_y(
    psd_tof: PSD_TOF,
    *,
    tdelay: float | None = None,
    twidth: float | None = None,
    ti: float | None = None,
    tf: float | None = None,
    show: bool = True,
    save: Path | str | None = None,
    log_scale: bool = False,
) -> plt.Figure:
    """
    Fig from a McStasScript Cyl_TOF detector (x, y, t) monitor summed over x.

    In:
    - psd_tofs: A PSD_TOF instance.
    - tdelay: Mcstas tdelay in s.
    - tdwidth: Mcstas twidth in s.
    - ti, tf: The time range is from ti to tf.
    - show: Displays the figure if True.
    - save: Path to save the figure. Thie figure is not saved by default.
    - log_scale: Uses log scale if True.

    Out:
    - fig: A Matplotlib figure
    """
    fig, ax = plt.subplots()

    monitor = psd_tof.get_dict()
    intensity, error, ncount = _get_monitor_data(monitor)

    ## Sum over both spatial dimensions
    nt = intensity.shape[2]
    bins = np.arange(nt)

    # Color map
    cmap = plt.colormaps["viridis"]
    norm = plt.Normalize(0, intensity.shape[0] - 1)

    mask = tdelay is not None and twidth is not None

    for i in range(intensity.shape[0]):
        ax.plot(
            bins*twidth/nt + tdelay if mask else bins,
            np.sum(intensity[i, :, :], axis=0),
            color=cmap(norm(i)),
            alpha=0.6,
        )

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    fig.colorbar(sm, ax=ax, label="Y bin")

    ax.set_ylabel("Intensity")

    if mask:
        ax.set_xlabel("Time s")
    else:
        ax.set_xlabel("TOF bin")

    ax.set_xlim(ti, tf)

    _finalize_figure(fig, show=show, save=save, log_scale=log_scale)

    return fig


def compare_tof(
    psd_tof1: PSD_TOF,
    psd_tof2: PSD_TOF,
    *,
    tdelay: float | None = None,
    twidth: float | None = None,
    ti: float | None = None,
    tf: float | None = None,
    show: bool = True,
    save: Path | str | None = None,
) -> plt.Figure:
    """
    Fig from a McStasScript Cyl_TOF detector (x, y, t) monitor summed over x and y.

    In:
    - psd_tof1: A PSD_TOF instance.
    - psd_tof2: A PSD_TOF instance.
    - tdelay: Mcstas tdelay in s, must be the same for the 2 PSD_TOF instances.
    - tdwidth: Mcstas twidth in s, must be the same for the 2 PSD_TOF instances.
    - ti, tf: The time range is from ti to tf.
    - show: Displays the figure if True.
    - save: Path to save the figure. Thie figure is not saved by default.
    - log_scale: Uses log scale if True.

    Out:
    - fig: A Matplotlib figure
    """
    monitor1 = psd_tof1.get_dict()
    monitor2 = psd_tof2.get_dict()

    i1, e1, _ = _get_monitor_data(monitor1)
    i2, e2, _ = _get_monitor_data(monitor2)

    if i1.shape != i2.shape:
        raise ValueError("PSD_TOF must contain arrays with identical shapes.")

    i1, e1 = _normalize_intensity(i1, e1)
    i2, e2 = _normalize_intensity(i2, e2)

    # Difference and propagated uncertainty
    difference = i1 - i2
    error = np.sqrt(e1**2 + e2**2)

    fig = plot_tof(
        PSD_TOF(difference, error, np.zeros_like(difference)),
        tdelay=tdelay,
        twidth=twidth,
        ti=ti,
        tf=tf,
        show=show,
        save=save,
        log_scale=False,
    )

    return fig


def plot_psd_tof(
    psd_tof: PSD_TOF,
    *,
    ti: int = 0,
    tf: int | None = None,
    show: bool = True,
    save: Path | str | None = None,
    log_scale: bool = False,
    marginals: bool = True,
) -> plt.Figure:
    """
    Fig from a McStasScript Cyl_TOF detector (x, y, t) monitor summed over the time frame ti to tf.

    In:
    - psd_tof: PSD_TOF instance.
    - ti: Index of the first time frame used.
    - tf: Index of the first time frame not used (ti:tf).
    - show: Displays the figure if True.
    - save: Path to save the figure. Thie figure is not saved by default.
    - log_scale: Uses log scale if True.
    - marginals: Add x and y projections if True.

    Out:
    - fig: A Matplotlib figure
    """
    monitor = psd_tof.get_dict()
    intensity, error, ncount = _get_monitor_data(monitor)

    monitor = {
        # Sum over time window
        key: np.sum(array[:,:,ti:tf], axis=2)
        for key, array in zip(
            ["Intensity", "Error", "Ncount"],
            [intensity, error, ncount],
        )
    }

    fig = plot_2d_monitor(
        monitor,
        show=show,
        save=save,
        log_scale=log_scale,
        marginals=marginals,
    )

    return fig


def compare_psd_tof(
    psd_tof1: PSD_TOF,
    psd_tof2: PSD_TOF,
    *,
    ti: int = 0,
    tf: int | None = None,
    show: bool = True,
    save: Path | str | None = None,
) -> plt.Figure:

    monitor1 = psd_tof1.get_dict()
    monitor2 = psd_tof2.get_dict()

    i1, e1, _ = _get_monitor_data(monitor1)
    i2, e2, _ = _get_monitor_data(monitor2)

    if i1.shape != i2.shape:
        raise ValueError("PSD_TOF must contain arrays with identical shapes.")

    i1, e1 = _normalize_intensity(i1, e1)
    i2, e2 = _normalize_intensity(i2, e2)

    # Difference and propagated uncertainty
    difference = i1 - i2
    error = np.sqrt(e1**2 + e2**2)

    fig = plot_psd_tof(
        PSD_TOF(difference, error, np.zeros_like(difference)),
        ti=ti,
        tf=tf,
        show=show,
        save=save,
        log_scale=False,
    )

    return fig


def plot_spherical_monitor_2d(
    monitor: dict,
    *,
    show: bool = True,
    save: Path | str | None = None,
    log_scale: bool = False,
    marginals: bool = True,
) -> plt.Figure:
    """
    Fig from a McStasScript Monitor_nd spherical (theta, phi) monitor in 2D.
    McStas:
    - theta: x/z
    - phi: y/z

    In:
    - monitor: Monitor data, a dict with 3 entries: 'Intensity', 'Error', 'Ncount'.
    Each of them is a 2D Numpy array of shape (n_bins_phi, n_bins_theta).
    - show: Displays the figure if True.
    - save: Path to save the figure. Thie figure is not saved by default.
    - log_scale: Uses log scale if True.
    - marginals: Add x and y projections if True.

    Out:
    - fig: A Matplotlib figure
    """
    theta_lim = (-180.0, 180.0)
    phi_lim = (-90.0, 90.0)
    extent = [theta_lim[0], theta_lim[1], phi_lim[0], phi_lim[1]]

    intensity, error, ncount = _get_monitor_data(monitor)

    fig, ax_2d = plt.subplots()

    ax_2d.set_xlabel("theta [deg]")
    ax_2d.set_ylabel("phi [deg]")
    ax_2d.set_xlim(*theta_lim)
    ax_2d.set_ylim(*phi_lim)

    # Main 2D plot
    im = ax_2d.imshow(
        intensity,
        origin="lower",
        aspect="auto", # must be auto if the window is resized
        interpolation="nearest",
        cmap="inferno",
        extent=extent,
    )

    _set_colobar(fig, im, ax_2d)

    # 1D projections
    if marginals:
        gs = fig.add_gridspec(
            2, 2,
            width_ratios=[1, 4],
            height_ratios=[1, 4],
            wspace=0.05,
            hspace=0.05
        )

        ax_2d.set_subplotspec(gs[1, 1])

        # Phi distribution (left)
        ax_y = fig.add_subplot(gs[1, 0], sharey=ax_2d)
        ax_y.invert_xaxis()
        if log_scale: ax_y.set_xscale("log")
        ax_y.tick_params(labelleft=False)

        _plot_1d_helper(
            ax_y,
            intensity,
            error,
            axis=1,
            axis_lim=phi_lim,
            orientation="vertical",
            log_scale=log_scale,
        )

        # Theta distribution (top)
        ax_x = fig.add_subplot(gs[0, 1], sharex=ax_2d)
        if log_scale: ax_x.set_yscale("log")
        ax_x.tick_params(labelbottom=False)

        _plot_1d_helper(
            ax_x,
            intensity,
            error,
            axis=0,
            axis_lim=theta_lim,
            orientation="horizontal",
            log_scale=log_scale,
        )

    _finalize_figure(fig, show=show, save=save, log_scale=log_scale)

    return fig


def plot_spherical_monitor_3d(
    monitor: dict,
    *,
    show: bool = True,
    save: Path | str | None = None,
    log_scale: bool = False,
) -> plt.Figure:
    """
    Fig from a McStasScript Monitor_nd spherical (theta, phi) monitor in 3D.
    McStas:
    - theta: x/z
    - phi: y/z

    In:
    - monitor: Monitor data, a dict with 3 entries: 'Intensity', 'Error', 'Ncount'.
    Each of them is a 2D Numpy array of shape (n_bins_phi, n_bins_theta).
    - show: Displays the figure if True.
    - save: Path to save the figure. Thie figure is not saved by default.
    - log_scale: Uses log scale if True.

    Out:
    - fig: A Matplotlib figure
    """
    theta_lim = (-180.0, 180.0)
    phi_lim = (-90.0, 90.0)
    extent = [theta_lim[0], theta_lim[1], phi_lim[0], phi_lim[1]]

    intensity, error, ncount = _get_monitor_data(monitor)
    data = intensity
    n_bins_phi, n_bins_theta = data.shape

    theta = np.linspace(-180, 180, n_bins_theta, endpoint=False)
    phi = np.linspace(-90, 90, n_bins_phi, endpoint=False)

    theta, phi = np.meshgrid(np.deg2rad(theta), np.deg2rad(phi))

    x = np.cos(phi) * np.sin(theta)
    y = np.sin(phi)
    z = np.cos(theta) * np.cos(phi)

    fig = plt.figure()

    ax = fig.add_subplot(projection="3d")

    im = ax.plot_surface(
        x, y, z,
        facecolors=plt.cm.inferno(
            plt.Normalize(vmin=np.nanmin(data), vmax=np.nanmax(data))(data)
        ),
        rstride=1,
        cstride=1,
        shade=False,
    )

    mappable = plt.cm.ScalarMappable(
        cmap="inferno",
        norm=plt.Normalize(vmin=np.nanmin(data), vmax=np.nanmax(data))
    )
    fig.colorbar(mappable, ax=ax, shrink=0.6, label="Intensity")

    ax.set_box_aspect([1, 1, 1])
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_zlabel("Z")

    _finalize_figure(fig, show=show, save=save, log_scale=log_scale)

    return fig
