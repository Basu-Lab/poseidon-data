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
#
# pyenv activate env-385-new


import os
import sys
import json
import numpy as np
import pandas as pd




version            = '20250810'

variables = [ "Inorganic nitrogen (ammonia, nitrate and nitrite)",    # our flowchart for "Nitrogen" does not use this
              "Organic Nitrogen",                                     # our flowchart for "Nitrogen" does not use this
              "Total Nitrogen, mixed forms",                          # our flowchart for "Nitrogen" does not use this
              "Nitrite",                                      
              "Inorganic nitrogen (nitrate and nitrite)",
              "Nitrate",
              "Soluble Reactive Phosphorus (SRP)",                    # Nandita said not to use
              "Orthophosphate",                                       # Nandita said not to use
              "Total Phosphorus, mixed forms"]

data_subfoldername_in = os.path.join('..','..','data','step_2_filtered_data',version)
if not( os.path.exists(data_subfoldername_in) ):
    raise ValueError('Folder {} not found. Please assure that the version of the filtered data (-v) is a name of a sufolder that actually exists.'.format(data_subfoldername_in))

data = {}
duplicate = 0
for variable in variables:
    filename_var = os.path.join(data_subfoldername_in,variable.replace(',','').replace(' ','_')+"_obs.json")

    print("Read data from: {}".format(filename_var))
    with open(filename_var, 'r', encoding='utf-8') as ff:
        tmp = json.load(ff)

    for station in tmp['value']:

        if int(station['Id']) in data.keys():
            duplicate += 1
            if data[int(station['Id'])]['lat'] != float(station['Latitude']):
                raise ValueError('Mismatch latitude')
            if data[int(station['Id'])]['lon'] != float(station['Longitude']):
                raise ValueError('Mismatch longitude')
        else:
            data[int(station['Id'])] = {'lat':float(station['Latitude']), 'lon':float(station['Longitude'])}

    print('>>> Number of stations accumulated: {}'.format(len(data)))


df = pd.DataFrame(data)
df = df.T
df = df.sort_index()
df.to_csv(os.path.join('..','..','data','step_x_post-processing','extract_coordinates_only','coordinates_wq_stations.csv'), index_label="Station ID")

stop


