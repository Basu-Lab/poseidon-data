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
# python get_station_DOIs_raw_data.py




import os
import sys
import datetime


before_meghan = True    # only stations are pulled --> then request information about:
#                       #          DOI
#                       #          Dataset Name
#                       #          Data Collection Organization
#                       #          Org Type

source          = 'offline'   # data have been downloaded with script "1_download_raw_data_from_dataset.py"
versions_offline = ['20240117','20250808','20250929']    # '20250929' is metadata only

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



data_loc = {}
data_meta = {}
print("")
for variable in variables:

    print("Working on variable: {}".format(variable))

    for version_offline in versions_offline:

        # read csv file of locations to a list of dictionaries
        filename_loc = os.path.join('..','..','data','step_1_offline_data',version_offline,'Locations_for_variable_{}.csv'.format(variable.replace(' ','_')))

        if source == 'offline':

            if Path(filename_loc).exists():
                with open(filename_loc, 'r') as ff:
                    csv_reader = csv.DictReader(ff)
                    data = [row for row in csv_reader]

                if len( data_loc ) == 0:
                    data_loc = { 'value': data }
                else:
                    data_loc = { 'value': data_loc['value'] + data }
            #else:
            #    raise ValueError('File {} not found.'.format(filename_loc))
                # data_loc = { 'value': [] }

        else:
            raise ValueError('Source type not implemented. Needs to be one of ["offline"]')


        # read csv file of locations to a list of dictionaries
        filename_meta = os.path.join('..','..','data','step_1_offline_data',version_offline,'Metadata_for_variable_{}.csv'.format(variable.replace(' ','_')))

        if source == 'offline':

            if Path(filename_meta).exists():
                with open(filename_meta, 'r') as ff:
                    csv_reader = csv.DictReader(ff)
                    data = [row for row in csv_reader]
 
                if len( data_meta ) == 0:
                    data_meta = { 'value': data }
                else:
                    data_meta = { 'value': data_meta['value'] + data }
            #else:
            #    raise ValueError('File {} not found.'.format(filename_meta))
                # data_meta = { 'value': [] }

        else:
            raise ValueError('Source type not implemented. Needs to be one of ["offline"]')

        
# get unique DOIs
dois = np.sort( np.unique( [ data_loc['value'][ii]['DOI'] for ii in range(len(data_loc['value'])) ] ) )

# create DataFrame with DOI column
df_doi = pd.DataFrame({"DOI": dois})

# convert data_meta to DataFrame
meta_df = pd.DataFrame(data_meta["value"])

# merge with df_doi on DOI
df_doi = df_doi.merge(
    meta_df[["DOI", "DatasetName", "DataCollectionOrganization"]],
    on="DOI",
    how="left"
)

# rename columns to match desired header names
df_doi = df_doi.rename(
    columns={
        "DatasetName": "Dataset Name",
        "DataCollectionOrganization": "Data Collection Organization"
    }
)

# add empty columns
df_doi["Org Type"] = ""

# remove duplicates
df_doi = df_doi.drop_duplicates().reset_index(drop=True)

# save to file
csvfile = os.path.join('..','..','data','step_1_offline_data',version_offline,'dois_all_stations_all_variables.csv')
df_doi.to_csv(csvfile, index=False)

print("")
print("Wrote: {}".format(csvfile))    
