#! /usr/bin/env python
# -*- coding: utf-8 -*-
#
#
# Copyright 2016-2025 Juliane Mai - juliane.mai(at)uwaterloo.ca
#
# License
# This file is part of Juliane Mai's personal code library.
#
# Juliane Mai's datastream code library is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# Juliane Mai's datastream code library is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Lesser General Public License for more details.

# You should have received a copy of the GNU Lesser General Public License
# along with Juliane Mai's datastream code library.  If not, see <http://www.gnu.org/licenses/>.

# original script was provided by Meghan McLeod (DataStream; Jan 18, 2024)
#
# pyenv activate env-3.10.13
# python analyse_detections_limits_per_method.py




import os
import sys
import datetime


source          = 'offline'   # data have been downloaded with script "1_download_raw_data_from_dataset.py"
version_offline = '20240117'  #'20240117' # when were data downloaded? name of folder in "offline_data";
versions_offline = ['20240117','20250808']

# name of subfolder for filtered data
subfoldername = '20250929'

silent = True

# -----------------------
# add subolder scripts/lib to search path
# -----------------------
dir_path = os.path.dirname(os.path.realpath(__file__))
sys.path.append(dir_path+'/lib')

import argparse
import requests
import json
import numpy as np
from pathlib import Path
import csv
import pandas as pd

# to create plots
import matplotlib as mpl
import matplotlib.pyplot as plt
plt.close('all')
mpl.use('Agg')
import matplotlib.dates as mdates
import matplotlib.patches as mpatches



variables = [ #
              #
              #                                           # MethodSpeciation
              # ## "Organic phosphorus",                    # as P                         # has no datapoints for filtered/unfiltered
              "Soluble Reactive Phosphorus (SRP)",        # as P or PO4 * 0.326 = as P
              "Orthophosphate",                           # as P or PO4 * 0.326 = as P
              "Total Phosphorus, mixed forms",            # as P or PO4 * 0.326 = as P
              #
              #"Inorganic nitrogen (ammonia, nitrate and nitrite)",  # as N    ------> Nandita/Kim "dont do this one anymore" (Aug 25, 2025)
              "Organic Nitrogen",                                    # as N
              "Total Nitrogen, mixed forms",                         # as N
              "Nitrite",                                             # as N or NO2 * 0.304 = as N
              "Inorganic nitrogen (nitrate and nitrite)",            # as N   
              "Nitrate",                                             # as N or NO3 * 0.225 = as N
              ]

filenames = []
for variable in variables:
    csvfile = os.path.join('..','..','data','step_2_filtered_data',subfoldername,'figures','detection_limit_info_{}.csv'.format(variable.replace(',','').replace(' ','_')))
    filenames.append(csvfile)

# read all CSVs into a list of DataFrames
dfs = [pd.read_csv(f) for f in filenames]

# concatenate into one DataFrame
df = pd.concat(dfs, ignore_index=True)

# get all methods
methods = df["ResultAnalyticalMethodName"].dropna().unique().tolist()

# get all speciations
speciations = df["MethodSpeciation"].dropna().unique().tolist()

# group by both columns
summary_df = (
    df.groupby(["ResultAnalyticalMethodName", "MethodSpeciation"])["ResultValue"]
      .agg(median="median", count="count")  # calculate median and number of values
      .reset_index()  # turn index into columns
)

# optionally sort by method and then speciation
summary_df = summary_df.sort_values(
    by=["ResultAnalyticalMethodName", "MethodSpeciation"]
).reset_index(drop=True)

# write to CSV
csvfile = os.path.join('..','..','data','step_2_filtered_data',subfoldername,'figures','detection_limit_info_ALL.csv')
summary_df.to_csv(csvfile, index=False)


if True:

    # plot settings
    textsize    = 14          # standard text size
    msize       = 5           # marker size
    lwidth      = 1.5         # linewidth
    alwidth     = 1.0         # axis line width
    dpi         = 300         # dpi=100 --> filesize 220kB, dpi=600 --> filesize 1.8MB
    ifig        = 0           # initialize counter
    transparent = False
    bbox_inches = 'tight'
    pad_inches  = 0.035
    #mpl.use('Agg') # set directly after import matplotlib
    mpl.rc('figure', figsize=(8.27,11.69)) # a4 portrait
    mpl.rc('font',**{'family':'sans-serif','sans-serif':['Helvetica']})
    mpl.rc('text.latex') #, unicode=True)
    mpl.rc('savefig', dpi=dpi, format='png')
    mpl.rc('font', size=textsize)
    mpl.rc('lines', linewidth=lwidth, color='black')
    mpl.rc('axes', linewidth=alwidth, labelcolor='black')
    mpl.rc('path', simplify=False) # do not remove
    mpl.rcParams['axes.formatter.use_locale'] = True

    colors = [
        '#ffffff', #   0.00           - white
        '#98cbfe', #   0.10 -    0.50 - light blue
        '#0098fe', #   0.50 -    1.00 - medium blue
        '#222cff', #   1.00 -    2.50 - dark blue
        '#00fe65', #   2.50 -    5.00 - light green
        '#00cb00', #   5.00 -    7.50 - medium green
        '#009800', #   7.50 -   10.00 - green
        '#006500', #  10.00 -   15.00 - dark green
        '#fefe32', #  15.00 -   20.00 - yellow
        '#fecb00', #  20.00 -   25.00 - light orange
        '#fe9800', #  25.00 -   30.00 - orange
        '#fe6500', #  30.00 -   40.00 - dark orange
        '#fe0000', #  40.00 -   50.00 - red
        '#fe0098', #  50.00 -   75.00 - pink
        '#9832cb', #  75.00 -  100.00 - light purple
        '#650098', # 100.00 -  150.00 - purple
        '#989898'  # 150.00 -  250.00 - gray
        ]

        
    for speciation in speciations:
        
        pngfile = os.path.join('..','..','data','step_2_filtered_data',subfoldername,'figures','detection_limit_info_ALL_{}.png'.format(speciation))
    
        # -------------------------------------------------------------------------
        # Create figure object
        # -------------------------------------------------------------------------
        ifig += 1
        iplot = 0
        if not(silent): print('     Plot - Fig ', ifig, ' ::  ',pngfile)
        fig = plt.figure(ifig)

        pwidth  = 0.5
        pheight = 0.2
        pdistx  = 0.10
        pdisty  = 0.06

        if len(methods) < 20:
            ncols = 3
        elif len(methods) < 100:
            ncols = 10
        else:
            ncols = 15
        nrows = 50

        if len(methods) > ncols*nrows:
            raise ValueError('We have {} methods but can only plot {} panels.'.format(len(methods),ncols*nrows))

        # -------------------------------------------------------------------------
        # Create panel: one for each method
        # -------------------------------------------------------------------------
        for imethod,method in enumerate(methods):
            
            # histogram of values
            # vals_to_plot = [ ii['ResultValue'] for ii in data_quant_limit[method] ]

            vals_to_plot = df.loc[
                (df["ResultAnalyticalMethodName"] == method) & (df["MethodSpeciation"] == speciation), "ResultValue"
            ].tolist()

            if len(vals_to_plot) > 0:

                if not(isinstance(method, str)):
                    if np.isnan(method):
                        method = 'nan'
                elif method == '':
                    method = 'n/a'
                print('{:50s}: median detection limit = {:6.4f} (based on {:6d} values across all variables)'.format(method,np.median(vals_to_plot),len(vals_to_plot)))

                if len(vals_to_plot) > 0:
                    
                    iplot += 1

                    sub    = fig.add_axes( [pwidth*(imethod%ncols-1),pheight*(nrows-imethod//ncols),pwidth-pdistx,pheight-pdisty] )  # [left, bottom, width, height]
                    
                    sub.hist(vals_to_plot, color='blue', edgecolor='blue')

                    # Add labels and title
                    if imethod//ncols == len(methods)//ncols:
                        sub.set_xlabel('ResultDetectionQuantitationLimitMeasure [mg/L]')
                    if imethod%ncols == 0:
                        sub.set_ylabel('Frequency')
                    if method == '':
                        method_str = 'n/a'
                    else:
                        if len(method) > 50:
                            method_str = method[0:50]+'...'
                        else:
                            method_str = method
                    sub.text(0.5,1.0,method_str,
                                 fontsize=textsize,
                                 horizontalalignment="center",
                                 verticalalignment="bottom",
                                 transform=sub.transAxes)

                    # median
                    sub.text(0.95,0.95,'N = '+str(len(vals_to_plot)),
                                 fontsize=textsize-2,
                                 horizontalalignment="right",
                                 verticalalignment="top",
                                 transform=sub.transAxes)
                    sub.text(0.95,0.85,'median = {:.5f}'.format(np.median(vals_to_plot)),
                                 fontsize=textsize-2,
                                 horizontalalignment="right",
                                 verticalalignment="top",
                                 transform=sub.transAxes)
                    sub.text(0.95,0.75,'range = [{:.5f},{:.5f}]'.format(np.min(vals_to_plot),np.max(vals_to_plot)),
                                 fontsize=textsize-2,
                                 horizontalalignment="right",
                                 verticalalignment="top",
                                 transform=sub.transAxes)

                    if iplot == 2:
                        sub.text(0.5,1.2,variable,
                                 fontsize=textsize+4,
                                 horizontalalignment="center",
                                 verticalalignment="bottom",
                                 transform=sub.transAxes)

        fig.savefig(pngfile, transparent=transparent, bbox_inches=bbox_inches, pad_inches=pad_inches)
        plt.close(fig)

        print('Wrote: {}'.format(pngfile))
    
