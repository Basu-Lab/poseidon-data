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
# python 1_download_raw_data_from_datastream.py






# pip install git+https://github.com/datastreamapp/datastream-py
from datastream_py import set_api_key, locations, records, metadata, observations
import pandas as pd
import csv
import os
import datetime

# checking of API key 
username = None
username = os.environ.get("USER") or os.environ.get("USERNAME")
if not(username is None):
    if username == 'julemai':
        # this is Julie's API key
        set_api_key("qoaJ6s42ryD2wGezfzkDhx9qSek1YGal")
    else:
        # consider requesting your own
        raise ValueError('There is currently no API key for user "{}" defined. Please request your own under and then add to the script!\n Go to: {}'.format(
            username,'https://docs.google.com/forms/d/1SjPVeblz2QFaghpiBZPZKOVNKXgw5UMnAtJLJS1tQYI'))

variables = [                                            
              "Soluble Reactive Phosphorus (SRP)",        
              "Orthophosphate",                           
              "Total Phosphorus, mixed forms",            
              "Inorganic nitrogen (ammonia, nitrate and nitrite)",   
              "Organic Nitrogen",                                   
              "Total Nitrogen, mixed forms",                     
              "Nitrite",                                            
              "Inorganic nitrogen (nitrate and nitrite)",          
              "Nitrate",                                          
              ]

# create subfolder with name "data/step_1_offline_data/YYYYMMDD"
subfoldername = '{:04d}{:02d}{:02d}'.format(datetime.datetime.today().year,datetime.datetime.today().month,datetime.datetime.today().day)
subfolderpath = os.path.join('..','data','step_1_offline_data',subfoldername)

if not(os.path.exists(subfolderpath)):
    os.mkdir(subfolderpath)
#else:
#    raise ValueError('Folder {} already exists. Either rename or delete that folder to initiate another download of DataStream data.'.format(subfolderpath))
           


for variable in variables:

    print("")
    print("Working on variable: {}".format(variable))
    filt = "CharacteristicName eq '{}'".format(variable) # filter by one char at a time  
    
    print('Pulling and writing metadata')


    # ########
    # METADATA
    # ########
    
    # Get locations for given parameter
    metas = metadata({'$top': 5000,
                       '$filter': filt,
                       })
    

    # write location data to a csv 
    csvName = os.path.join(subfolderpath,"Metadata_for_variable_{}.csv".format(variable.replace(' ','_')))
    if not(os.path.exists(csvName)):
        i=0
        with open(csvName, 'w', newline='') as csvfile:
            for imeta in metas:
                i=i+1
                # for the first observation pull the field names and use those to write to csv
                if i==1:
                    field_names = list(dict.keys(imeta))
                    writer = csv.DictWriter(csvfile, fieldnames=field_names)  
                    writer.writeheader()
                # for each metadata record, write to the csv                 
                writer.writerow(imeta)
    else:
        print('Skipping {} since file already exists.'.format(csvName))

    print('Pulling and writing locations')
    
    # ########
    # LOCATIONS
    # ########
    
    # Get locations for given parameter
    locs = locations({'$top': 5000,
                       '$filter': filt,
                       })
    

    # write location data to a csv 
    csvName = os.path.join(subfolderpath,"Locations_for_variable_{}.csv".format(variable.replace(' ','_')))
    if not(os.path.exists(csvName)):
        i=0
        with open(csvName, 'w', newline='') as csvfile:
            for location in locs:
                i=i+1
                # for the first observation pull the field names and use those to write to csv
                if i==1:
                    field_names = list(dict.keys(location))
                    writer = csv.DictWriter(csvfile, fieldnames=field_names)  
                    writer.writeheader()
                # for each location, write to the csv                 
                writer.writerow(location)
    else:
        print('Skipping {} since file already exists.'.format(csvName))
            
    # ########
    # OBSERVATIONS
    # ########
    
    print('Pulling and writing observations')
    
    # pull obervation data for this parameter 
    results = observations({'$top': 5000,'$filter': filt,
                            })
    
    #write observation data to csv 
    csvName = os.path.join(subfolderpath,"Observations_for_variable_{}.csv".format(variable.replace(' ','_')))
    if not(os.path.exists(csvName)):
        i=0
        with open(csvName, 'w', newline='') as csvfile:
            for observation in results: 
                i=i+1
                # for the first observation pull the field names and use those to write to csv
                if i==1:
                    field_names = list(dict.keys(observation))
                    writer = csv.DictWriter(csvfile, fieldnames=field_names)  
                    writer.writeheader()
                # for each record, write to the csv                 
                writer.writerow(observation)
    else:
        print('Skipping {} since file already exists.'.format(csvName))
   
