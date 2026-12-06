#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on 07/01/2026 11:42:12

@author: psakic
"""

import pandas as pd
#import polars as pl

from geodezyx import utils, volc_deform, utils_xtra
import datetime as dt
import matplotlib as mpl

xyz_dic = {
    "BOMG": [3352122.640732463, 4915723.753034734, -2297076.907396815],
    "BORG": [3352179.468244755, 4915389.35801885, -2297785.106621451],
    "C98G": [3349647.071016342, 4918290.539762681, -2292685.261361883],
    "CASG": [3342033.023264375, 4922773.708655806, -2290074.971696334],
    "CFNG": [3349537.184260634, 4916753.630176714, -2296761.787795528],
    "CRAG": [3347500.97944078, 4917914.352085327, -2294826.506682635],
    "DERG": [3351077.500251723, 4916251.558666458, -2297303.247570688],
    "DSRG": [3351348.575051963, 4915747.889372488, -2298064.221329384],
    "ENCG": [3354597.116872568, 4913638.028335221, -2297376.880814932],
    "ENOG": [3353268.038184023, 4914797.26627217, -2296549.933107008],
    "FEUG": [3340804.842314329, 4916311.646266831, -2305336.814085809],
    "FJAG": [3350995.968928102, 4916475.044280337, -2295856.459849963],
    "FOAG": [3350528.01283789, 4915139.525874629, -2299179.008076069],
    "FREG": [3353758.5735742, 4915576.557677006, -2292887.943071418],
    "GBNG": [3343297.13748501, 4919838.611709842, -2294437.898300031],
    "GBSG": [3344238.331729389, 4917088.44551912, -2299848.399194048],
    "GITG": [3354343.97136548, 4914925.741250496, -2294766.595995225],
    "GPNG": [3347812.884805933, 4917375.372526649, -2296671.256797257],
    "GPSG": [3346186.407024792, 4916676.421682362, -2299378.496052825],
    "HDLG": [3343663.622590312, 4918310.037725286, -2297365.60844327],
    "MAIG": [3383479.378135485, 4901531.448891763, -2280412.059167621],
    "PBRG": [3357258.662478508, 4913169.130239947, -2294728.333650563],
    "PRAG": [3350809.181810517, 4913568.597968383, -2302266.991206395],
    "PVDG": [3348379.438174965, 4916189.740796518, -2299156.356559711],
    "RVAG": [3352538.751430386, 4914422.556831216, -2298369.016684549],
    "SNEG": [3351359.653965392, 4916209.867089082, -2296999.327082343],
    "TRCG": [3342109.774250217, 4917359.715981821, -2301525.627671301],
}

if utils.get_computer_name() == "HPEB8a":
    tot_prq_path = (
        "/home/sakic/aaa_FOURBI/OVPF_static-start_ULT_01min_03days_all.parquet"
    )
    outdir_plots = (
        "/home/sakic/IPGP_WORK/OVS/GNSS_OVS/2601_OVPF_erruption_all/060_plots"
    )
    mpl_cfg = "/home/sakic/CODES/geodezyx_toolbox_PS_perso_scripts/MISC/matplotlib_env/2602_new_on_HPEB8a/matplotlibrc_PSmpl02a.rc"
elif utils.get_computer_name() == "volcalcgnss":
    tot_prq_path = "/backuped/calcgnss/rtklib_results/OVPF_static-start_ULT/07days_01min/OVPF_static-start_ULT_all.parquet"
    outdir_plots = (
        "/backuped/calcgnss/rtklib_results/OVPF_static-start_ULT/07days_01min/plots"
    )
    mpl_cfg = "/opt/softs_gnss/geodezyx/misc/matplotlib_env/matplotlibrc_PSmpl02a.rc"
elif utils.get_computer_name() == "PitonTayePoule":
    tot_prq_path = "/mnt/DonneesTemporaires/Geodesy/GNSS/rtklib_process/result/PF/ULT/07days_01min/OVPF_static-start_ULT_all.parquet"
    outdir_plots = (
        "/mnt/DonneesTemporaires/Geodesy/GNSS/rtklib_process/result/PF/ULT/07days_01min/plots"
    )
    mpl_cfg = "/opt/geodezyx/misc/matplotlib_env/matplotlibrc_PSmpl02a.rc"
else:
    print("Unknown computer name, please set the paths manually")


mpl.rc_file(mpl_cfg)


# rovbas_pairs = [('BOMG', 'GITG'),
# ('BORG', 'GITG'),
# ('CFNG', 'GITG'),
# ('DERG', 'GITG'),
# ('DSRG', 'GITG'),
# ('SNEG', 'GITG'),
# ('BOMG', 'DSRG'),
# ('DSRG', 'BOMG'),
# ('BOMG', 'SNEG'),
# ('SNEG', 'BOMG'),
# ('SNEG', 'DSRG'),
# ('DSRG', 'SNEG'),
# ('SNEG', 'DERG'),
# ('DERG', 'SNEG'),
# ('DERG', 'DSRG'),
# ('DSRG', 'DERG')]

rovbas_pairs = [
    ("BOMG", "GITG"),
    ("BORG", "GITG"),
    ("CFNG", "GITG"),
    ("DERG", "GITG"),
    ("DSRG", "GITG"),
    ("SNEG", "GITG"),
    ### New direct baselines
    ("BOMG", "BORG"),
    ("BOMG", "DERG"),
    ("BOMG", "DSRG"),
    ("BOMG", "SNEG"),
    ("BORG", "DERG"),
    ("BORG", "DSRG"),
    ("BORG", "SNEG"),
    ("DERG", "DSRG"),
    ("DERG", "SNEG"),
    ("DSRG", "SNEG"),
    ### old direct baselines
    # ('SNEG', 'DERG'),
    # ('DERG', 'DSRG'),
    # ('DSRG', 'BORG'),
    # ('BORG', 'BOMG'),
    # ('BOMG', 'SNEG'),
    # ('SNEG', 'DSRG'),
    # ('SNEG', 'BORG'),
    # ('DERG', 'BORG'),
    # ('DERG', 'BOMG'),
    # ('DSRG', 'BOMG'),
]

mean_win = 60 * 2 # en minutes
thd_ = 3.0
strain_win = 6 * 24

pivots = ["B593", "GITG"]
#pivot = "GITG"

START = dt.datetime.now() - dt.timedelta(days=45)
START = dt.datetime(2026, 3, 8)

# Pandas version
df_raw = pd.read_parquet(tot_prq_path, engine="auto")
df_all_pd = df_raw
df_all_pd["pivot"] = False
df_all_pd.loc[df_all_pd["base"].isin(pivots), "pivot"] = True

### decimation at minute
# df_all = df_all[df_all["epoch"].dt.second == 0]
df_all_pd = df_all_pd[pd.Timestamp(START) < df_all_pd["epoch"]]
df_nopivo_pd = df_all_pd[df_all_pd["pivot"] == False]
df_nopivo_pd = df_nopivo_pd[df_nopivo_pd["epoch"] > START]

# Polars version
# df_raw_pl = pl.read_parquet(tot_prq_path)
# df_all_pl = df_raw_pl.with_columns(
#     pl.col("base").is_in(pivots).alias("pivot")
# )
# # df_all_pl = df_all_pl.filter(pl.col("epoch").dt.second() == 0)
# df_all_pl = df_all_pl.filter(pl.col("epoch") > START)
# df_nopivo_pl = df_all_pl.filter(~pl.col("pivot"))


df_nopivo = df_nopivo_pd
df_all = df_all_pd

df_direct = volc_deform.calc_baselines(
    df_all,
    rov12_pairs=rovbas_pairs,
    mode="direct",
    bases_excluded=pivots,
    threshold_mad=thd_,
    xyz_dic_inp=xyz_dic,
    mean_win=mean_win,
    strain_win=strain_win,
)

df_virtu = volc_deform.calc_baselines(
    df_all,
    rov12_pairs=rovbas_pairs,
    mode="virtual",
    pivots=["GITG"],
    threshold_mad=thd_,
    mean_win=mean_win,
    strain_win=strain_win,
)

# del df_all_pl

d_col = "d_diff"
d_col = "d_mean0"

d_col = ["d_mean0", "d0"]
marker = ["", "."]
linestyle = ["-", ""]
alpha = [1., .1]

fig_direct, ax_direct = volc_deform.baselines_plot(
    df_direct,
    col=d_col,
    suptitle="Direct baselines",
    marker=marker,
    linestyle=linestyle,
    alpha=alpha,
    decim=1,
)

fig_direct.tight_layout()

fig_virtu, ax_virtu = volc_deform.baselines_plot(
    df_virtu,
    col=d_col,
    suptitle="Virtual baselines",
    marker=marker,
    linestyle=linestyle,
    alpha=alpha,
    decim=1,
)
fig_virtu.tight_layout()


out_prefix = "PDF_GNSS_NRT_"
out_exts = (
    ".png",
    ".eps",
)
utils_xtra.plot_utils.figure_saver(
    fig_direct,
    outdir_plots,
    out_prefix + "bl_direct",
    formt="A4",
    dpi=400,
    outtype=out_exts,
    tight_layout=True,
)

utils_xtra.plot_utils.figure_saver(
    fig_virtu,
    outdir_plots,
    out_prefix + "bl_virtu",
    formt="A4",
    dpi=400,
    outtype=out_exts,
    tight_layout=True,
)


#### Strain

strain_col = "strain"

fig_direct_strain, ax_direct_strain = volc_deform.baselines_plot(
    df_direct,
    col=strain_col,
    suptitle="Direct strain",
    ylabel="strain",
    marker=".",
    # linestyle="",
    plt_shift=0 * 2 * 10**-6,
    plt_factor=1,
    decim=1,
)

fig_virtu_strain, ax_virtu_strain = volc_deform.baselines_plot(
    df_virtu,
    col=strain_col,
    suptitle="Virtual strain",
    ylabel="strain",
    marker=".",
    linestyle="",
    plt_shift=2 * 10**-6,
    plt_factor=1,
    decim=1,
)


utils_xtra.plot_utils.figure_saver(
    fig_direct_strain,
    outdir_plots,
    out_prefix + "bl_direct_strain",
    formt="A4",
    dpi=400,
    outtype=out_exts,
    tight_layout=True,
)

utils_xtra.plot_utils.figure_saver(
    fig_virtu_strain,
    outdir_plots,
    out_prefix + "bl_virtu_strain",
    formt="A4",
    dpi=400,
    outtype=out_exts,
    tight_layout=True,
)
