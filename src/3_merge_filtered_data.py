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
# pyenv activate env-3.10.13

# python 3_merge_filtered_data.py --nutrient_type 'nitrogen'             --min_years_with_obs 15  --version=20250728
# python 3_merge_filtered_data.py --nutrient_type 'total phosphorus'     --min_years_with_obs 15  --version=20250728
# python 3_merge_filtered_data.py --nutrient_type 'dissolved phosphorus' --min_years_with_obs 15  --version=20250728

# python 3_merge_filtered_data.py --nutrient_type 'nitrogen'             --min_years_with_obs 0   --version=20250728
# python 3_merge_filtered_data.py --nutrient_type 'total phosphorus'     --min_years_with_obs 0   --version=20250728
# python 3_merge_filtered_data.py --nutrient_type 'dissolved phosphorus' --min_years_with_obs 0   --version=20250728

# some variables only available since "20250910" since allowed filter types changed then
# python 3_merge_filtered_data.py --nutrient_type 'nitrate'                     --min_years_with_obs 0   --version=20251009
# python 3_merge_filtered_data.py --nutrient_type 'organic nitrogen'            --min_years_with_obs 0   --version=20251009
# python 3_merge_filtered_data.py --nutrient_type 'total nitrogen'              --min_years_with_obs 0   --version=20251009
# python 3_merge_filtered_data.py --nutrient_type 'total phosphorus'            --min_years_with_obs 0   --version=20251009
# python 3_merge_filtered_data.py --nutrient_type 'orthophosphate'              --min_years_with_obs 0   --version=20251009
# python 3_merge_filtered_data.py --nutrient_type 'soluble reactive phosphorus' --min_years_with_obs 0   --version=20251009



# ----------------------------------------------
# nutrient_type = 'nitrogen' - stations='all'
# ----------------------------------------------
# Total number of stations with data:                        5973
# Total number of stations with more than 5 years with data: 1578
# Total number of stations with more than 10 years with data: 973
# Total number of stations with more than 15 years with data: 617

import os
import sys

import argparse
import json
import numpy as np
from pathlib import Path
import datetime
import pandas as pd



import argparse


do_JSON  = True      # Dumps observations of all stations into one JSON   
silent   = True      # if silent=True, not a lot of output printed on screen; if slient=False, very talkative screen
stations_to_process = ['04001000302', '04001302702', '04001304402', '04001305002', '04001305802', '04001308002', '04002701202', '04002701602',
            '10000200202', '16010900702', '16010900802', '16012401102', '16015900302', '16016400102', '16018400902', '16018401002',
            '16018401602', '16018402702', '16018403202', '16018403402', '16018403602', '16018403702', '16018406702', '16018407702',
            '16018409302', '16018409602', '16018409902', '16018410202', '16018410302', '16018410602']
stations_to_process='all'

nutrient_types     = 'nitrate,total phosphorus,orthophosphate'  # list of nutrient types to process
min_years_with_obs = 0              # stations only with at least this many years with data will be written to file (set to 0 to include all stations)
min_nobs           = 30             # minimum number of points (above or below detection limit)
min_nobs_not_detect_limit = 30      # minimum number of datapoints above detection limit
iqr_to_apply       = 6              # iqr multiplier to apply; e.g. iqr_to_apply=6 --> outliers values >= median + 6*iqr are discarded
version            = '20250728'     # version of filtered data; needs to be name of sub-folder in "data/step_2_filtered_data"
version            = '20250809'
version            = '20250810'
version            = '20250910'
version            = '20251009'

parser  = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter,
                                  description='''Merge filtered nutrient observations per variable (e.g., nitrate and nitrite) to combined nutrient observation (e.g., nitrogen).''')
parser.add_argument('-n', '--nutrient_types', action='store', default=nutrient_types, dest='nutrient_types',
                    help="Name of nutrient to be processes. Can be one of following or a comma-separated list of them: ['nitrogen', 'total phosphorus', 'orthophosphate'].")
parser.add_argument('-m', '--min_years_with_obs', action='store', default=min_years_with_obs, dest='min_years_with_obs',
                    help="Minimum nunber of years with data (Default: 0")
parser.add_argument('-v', '--version', action='store', default=version, dest='version',
                    help="Version of filtered data; needs to be name of sub-folder in 'data/step_2_filtered_data' (Default: None)")

args               = parser.parse_args()
nutrient_types     = args.nutrient_types
min_years_with_obs = args.min_years_with_obs
version            = args.version

min_years_with_obs = int(min_years_with_obs)
nutrient_types = nutrient_types.split(',')

data_subfoldername_in = os.path.join('..','data','step_2_filtered_data',version)
if not( os.path.exists(data_subfoldername_in) ):
    raise ValueError('Folder {} not found. Please assure that the version of the filtered data (-v) is a name of a sufolder that actually exists.'.format(data_subfoldername_in))

subfoldername = '{:04d}{:02d}{:02d}'.format(datetime.datetime.today().year,datetime.datetime.today().month,datetime.datetime.today().day)
data_subfoldername_out = os.path.join('..','data','step_3_merged_data',subfoldername)
if not(os.path.exists(data_subfoldername_out)):
    os.mkdir(data_subfoldername_out)

del parser, args



# ------------------------------------
# code starts here
# ------------------------------------


# -------------------------------
# get org types of stations --> to count how many datapoints of each type we have after each filter
# -------------------------------

# read CSV lookup manually created containing data data provider org types
csvfile = os.path.join('..','data','step_1_offline_data','doi_raw_stations_orgtype.csv')
if not( os.path.exists(csvfile) ):
    raise ValueError('File {} does not exist. Please create csv file with header: "DOI,Dataset Name,Data Collection Organization,Org Type". First columns can be filled with "python datastream/src/post-processing/get_station_DOIs_raw_data.py". Last column needs to be filled manally deciding which data provider type this is.'.format(csvfile))
else:
    doi_lookup = pd.read_csv(csvfile)

org_types = np.unique(list(doi_lookup['Org Type']))
org_types = [ oo.strip().lower() for oo in org_types ]

       

    

if do_JSON:

    # select nutrient variables that will be needed/merged for a nutrient type
    for nutrient_type in nutrient_types:

        nmergesteps = 8

        # description of merge steps
        nmergestep_names = [
            'merge step 0: amount of (filtered) data points',
            'merge step 1: reduction due to only using certain filter types',
            'merge step 2: reduction due to multiple values per day --> use median',
            'merge step 3: reduction due to merging multiple solutes into one',
            'merge step 4: reduction due to outliers',
            'merge step 5: reduction due to minimum number of datapoints (min_nobs; e.g., 30)',
            'merge step 6: reduction due to minimum number of datapoints above detection limit (min_nobs_not_detect_limit; e.g., 30)',
            'merge step 7: reduction due to minimum number of years w/ obs (min_years_with_obs; e.g., 0)'
            ]
        # count overall datapoints after each merge step
        nmergestep_vals = [ 0  for ii in range(nmergesteps) ]
         # count overall datapoints after each merge-step per org_type
        nmergestep_vals_org_types = { org_type : [ 0  for ii in range(nmergesteps) ] for org_type in org_types }
        
        # "Organic phosphorus",                                   # has no datapoints for filtered/unfiltered
        # "Inorganic nitrogen (ammonia, nitrate and nitrite)",    # almost no datapoints
        
        if nutrient_type == 'nitrate':
            variables = [ #
                      "Nitrite",                                      
                      "Inorganic nitrogen (nitrate and nitrite)",
                      "Nitrate",
                      ]
        elif nutrient_type == 'organic nitrogen':
            variables = [ #
                      "Organic Nitrogen"
                      ]
        elif nutrient_type == 'total nitrogen':
            variables = [ #
                      "Total Nitrogen, mixed forms"
                      ]
        elif nutrient_type == 'total phosphorus':
            variables = [ #
                      "Total Phosphorus, mixed forms"
                      ]
        elif nutrient_type == 'orthophosphate':
            variables = [ #
                      "Orthophosphate",                 
                      ]
        elif nutrient_type == 'soluble reactive phosphorus':
            variables = [ #
                      "Soluble Reactive Phosphorus (SRP)",
                      ]
        else:
            raise ValueError('Nutrient type not known.')


        print('\n\n')
        print('------------------------------')
        print('Process nutrient type: {}'.format(nutrient_type))
        print('------------------------------')

        # -------------------------------
        # load data
        # -------------------------------
        data = {}
        for variable in variables:

            filename_var = os.path.join(data_subfoldername_in,variable.replace(',','').replace(' ','_')+"_obs.json")
            print("Read data from: {}".format(filename_var))
            with open(filename_var, 'r', encoding='utf-8') as ff:
                data[variable] = json.load(ff)

                
        if stations_to_process == 'all':

            key_col = 'Id' # 'Id' is the DataStream Id of a station since ID might be empty
            stations = []
            for variable in variables:
                tmp = [ ii[key_col] for ii in data[variable]['value'] ]    
                print('Number of stations found for variable "{:40s}": {}'.format(variable,len(tmp)))
                stations = stations + tmp
            stations = np.unique(stations)

        else:

            # list of stations was given
            stations = stations_to_process
            
        print('Number of UNIQUE stations to process: {}'.format(len(stations)))
    
        
        # -------------------------------
        # filter data and merge multiple variables into one and handle multiple values per day
        # -------------------------------

        json_all_stations = {}

        nstations_with_enough_data = 0
        tmp_nobs = 0
        for istation,station in enumerate(stations):

            if not(silent):
                print('------------------------------------------------')
                print('Processing data for station: {} ({} of {})'.format(station,istation+1,len(stations)))
                print('------------------------------------------------')

            dates_all = []
            data_obs = { variable: {} for variable in variables }
            for variable in variables:

                nstations = len(data[variable]['value'])
                if nstations > 0:

                    filename_var = os.path.join(data_subfoldername_in,variable.replace(',','').replace(' ','_')+"_obs.json")

                    idx_station = [ ii for ii in range(nstations) if data[variable]['value'][ii][key_col] == station]   
                    if len(idx_station) == 1:
                        idx_station = idx_station[0]
                        if not(silent):
                            print('Station {} found in {}. idx = {}.'.format(station,filename_var,idx_station))
                    elif len(idx_station) == 0:
                        if not(silent):
                            print('Warning: Station {} not found in {}.'.format(station,filename_var))
                        continue
                    else:
                        raise ValueError('Station {} found multiple times in {}.'.format(station,filename_var))

                    # get lat and lon
                    station_lat = data[variable]['value'][idx_station]['Latitude']
                    station_lon = data[variable]['value'][idx_station]['Longitude']

                    # get org_type
                    doi = data[variable]['value'][idx_station]['DOI']
                    org_type = doi_lookup.loc[doi_lookup['DOI']==doi]['Org Type'].values[0].strip().lower()

                    # get all dates for that station's observations
                    nobs  = len(data[variable]['value'][idx_station]['observations'])
                    dates = [ data[variable]['value'][idx_station]['observations'][jj]['ActivityStartDate']        for jj in range(nobs) ]
                    obs   = [ data[variable]['value'][idx_station]['observations'][jj]['ResultValue']              for jj in range(nobs) ]
                    filt  = [ data[variable]['value'][idx_station]['observations'][jj]['ResultSampleFraction']     for jj in range(nobs) ]
                    limit = [ data[variable]['value'][idx_station]['observations'][jj]['ResultDetectionCondition'] for jj in range(nobs) ]

                    # --------------------------------
                    # 0. count what we start with
                    # --------------------------------
                    # merge step 0: amount of (filtered) data points
                    imergestep = 0
                    nmergestep_vals[imergestep] += nobs

                    # count by org-type
                    nmergestep_vals_org_types[org_type][imergestep] += nobs

                    # --------------------------------
                    # 1. pick only relevant filter types
                    # --------------------------------
                    for iidate,idate in enumerate(dates):
                        if nutrient_type == 'nitrate':
                            use_this = False
                            # there is a hierarchy for filter types:
                            # filtered >> dissolved >> unfiltered
                            if   variable == 'Inorganic nitrogen (nitrate and nitrite)' and filt[iidate].lower() in ["filtered","filtered, lab","filtered, field"]:
                                use_this = True
                            elif variable == 'Inorganic nitrogen (nitrate and nitrite)' and filt[iidate].lower() in ["dissolved"]:
                                use_this = True
                            elif variable == 'Inorganic nitrogen (nitrate and nitrite)' and filt[iidate].lower() in ["unfiltered"]:
                                use_this = True
                            if   variable == 'Nitrite' and filt[iidate].lower() in ["filtered","filtered, lab","filtered, field"]:
                                use_this = True
                            elif variable == 'Nitrite' and filt[iidate].lower() in ["dissolved"]:
                                use_this = True
                            elif variable == 'Nitrite' and filt[iidate].lower() in ["unfiltered"]:
                                use_this = True
                            if   variable == 'Nitrate' and filt[iidate].lower() in ["filtered","filtered, lab","filtered, field"]: #,"unfiltered","dissolved"]:
                                use_this = True
                            elif variable == 'Nitrate' and filt[iidate].lower() in ["dissolved"]:
                                use_this = True
                            elif variable == 'Nitrate' and filt[iidate].lower() in ["unfiltered"]:
                                use_this = True
                        elif nutrient_type == 'organic nitrogen':
                            use_this = False
                            if variable == "Organic Nitrogen" and filt[iidate].lower() in ["unfiltered"]:
                                use_this = True
                        elif nutrient_type == 'total nitrogen':
                            use_this = False
                            if variable == "Total Nitrogen, mixed forms" and filt[iidate].lower() in ["unfiltered","total"]:
                                use_this = True
                        elif nutrient_type == 'total phosphorus':
                            use_this = False
                            if variable == 'Total Phosphorus, mixed forms' and filt[iidate].lower() in ["unfiltered","total"]:
                                use_this = True
                        elif nutrient_type == 'orthophosphate':
                            use_this = False
                            if variable == 'Orthophosphate' and filt[iidate].lower() in ["filtered","filtered, lab","filtered, field","dissolved"]:
                                use_this = True  
                        elif nutrient_type == 'soluble reactive phosphorus':
                            use_this = False
                            if variable == "Soluble Reactive Phosphorus (SRP)" and filt[iidate].lower() in ["filtered","filtered, lab","filtered, field","dissolved"]:
                                use_this = True
                        else:
                            raise ValueError('Nutrient type not known.')

                        if use_this:
                            
                            if limit[iidate] in ["Below Detection/Quantification Limit (Recovered)",                 # value was empty but detection limit was given --> value was replaced w/ detection limit
                                                 "Below Detection/Quantification Limit",                             # value was specified and detection limit was given --> nothing was changed for value but WRTDS may want to know
                                                 'Zero value set to median detection limit this method (Recovered)', # value was zero and no detection limit given --> median of detection limits of this methods was used
                                                 'Zero value set to median detection limit all methods (Recovered)', # value was zero and no det. limit and det. method was given --> median of det. limits of all methods for thsi variable was used
                                                 "(Recovered)"]:                                                     # value was zero and detection limit was given --> value was replaced w/ detection limit
                                remark = '<'
                            else:
                                remark = ''
                            if idate in data_obs[variable].keys():
                                data_obs[variable][idate].append({'val':obs[iidate],'remark':remark})
                            else:
                                data_obs[variable][idate] = [{'val':obs[iidate],'remark':remark}]

                            # merge step 1: reduction due to only using certain filter types
                            imergestep = 1
                            nmergestep_vals[imergestep] += len([obs[iidate]])

                            # count by org-type
                            nmergestep_vals_org_types[org_type][imergestep] += len([obs[iidate]])
                            

                    # just to be on the safe side; because they got filtered and cant be used anymore
                    del nobs
                    del dates
                    del obs
                    del filt

                    # --------------------------------
                    # 2. average in case there is multiple observations
                    # --------------------------------
                    dates = list(np.sort(list(data_obs[variable].keys())))
                    for iidate,idate in enumerate(dates):
                            
                        # data_obs[variable][idate] = np.mean(data_obs[variable][idate])
                        tmp_nobs += len(data_obs[variable][idate])
                        vals = [ii['val']    for ii in data_obs[variable][idate]]
                        rems = [ii['remark'] for ii in data_obs[variable][idate]]
                        idx = np.argmin(np.abs(np.array(vals)-np.median(vals)))
                        data_obs[variable][idate] = {'val':np.median(vals),'remark':rems[idx]}

                        # merge step 2: reduction due to multiple values per day --> use median
                        imergestep = 2
                        nmergestep_vals[imergestep] += 1

                        # count by org-type
                        nmergestep_vals_org_types[org_type][imergestep] += 1
                    
                    # just collect all unique dates across all variables
                    dates_all.append(list(dates))

                    if not(silent):
                        print('---------------------------------------')
                        print('Variable: {}'.format(variable))
                        print('Station: {}'.format(station))
                        print('---------------------------------------')
                        print(dates)
                        print('')


            # flatten list
            dates_all = np.sort([ x for xs in dates_all for x in xs ])

            # --------------------------------
            # 3. combine solutes
            # --------------------------------
            # now combine all values to one time series
            data_obs_combined = { }
            for iidate,idate in enumerate(dates_all):

                # see flowcharts for variables here:
                # - flowchart_v2_Phosphorus_model_variables.key
                # - flowchart_v2_Nitrogen_model_variables.key
                
                if nutrient_type == 'nitrate':

                    ivals = { vv: data_obs[vv][idate] for vv in variables if idate in data_obs[vv].keys() }

                    if 'Inorganic nitrogen (nitrate and nitrite)' in ivals.keys():
                        data_obs_combined[idate] = data_obs['Inorganic nitrogen (nitrate and nitrite)'][idate]  # ["filtered","filtered, lab","filtered, field","unfiltered","dissolved"]
                    elif 'Nitrate' in ivals.keys():
                        if 'Nitrite' in ivals.keys():
                            if (data_obs['Nitrate'][idate]['remark'] == '<') or (data_obs['Nitrite'][idate]['remark'] == '<'):
                                # if either Nitrate or Nitrite was below detection limit --> result will also be labeled as below detection limit
                                remark = '<'
                            data_obs_combined[idate] = {'val':data_obs['Nitrate'][idate]['val'] + data_obs['Nitrite'][idate]['val'],
                                                        'remark':remark}                                         # ["filtered","filtered, lab","filtered, field","unfiltered","dissolved"]
                        else:
                            data_obs_combined[idate] = {'val':data_obs['Nitrate'][idate]['val'],
                                                        'remark':data_obs['Nitrate'][idate]['remark']}           # ["filtered","filtered, lab","filtered, field","unfiltered","dissolved"]
                            if not(silent):
                                print("Warning: Day {} has only Nitrate but no Nitrite. Only Nitrate value has been used.".format(idate))
                    else:
                        if not(silent):
                            print("Warning: Day {} has only Nitrite but no Nitrate. This date will be discarded.".format(idate))
                            
                elif nutrient_type == 'organic nitrogen':

                    data_obs_combined[idate] = data_obs["Organic Nitrogen"][idate]                  # ["unfiltered"]
                    
                elif nutrient_type == 'total nitrogen':

                    data_obs_combined[idate] = data_obs["Total Nitrogen, mixed forms"][idate]       # ["unfiltered","total"]
                    
                elif nutrient_type == 'total phosphorus':
                    
                    data_obs_combined[idate] = data_obs['Total Phosphorus, mixed forms'][idate]     # ["unfiltered","total"]
                    
                elif nutrient_type == 'orthophosphate':

                    data_obs_combined[idate] = data_obs['Orthophosphate'][idate]                    # ["filtered","filtered, lab","filtered, field","dissolved"]
                    
                elif nutrient_type == 'soluble reactive phosphorus':

                    data_obs_combined[idate] = data_obs['Soluble Reactive Phosphorus (SRP)'][idate] # ["filtered","filtered, lab","filtered, field","dissolved"]
                    
                else:
                    raise ValueError('Nutrient type not known.')

            # merge step 3: reduction due to merging multiple solutes into one
            imergestep = 3
            nmergestep_vals[imergestep] += len(data_obs_combined)

            # count by org-type
            nmergestep_vals_org_types[org_type][imergestep] += len(data_obs_combined)

            # --------------------------------
            # 4. outliers
            # --------------------------------

            if len(data_obs_combined)>0:
                data_tmp = [ data_obs_combined[ii]['val'] for ii in data_obs_combined ]
                med = np.median(data_tmp)
                iqr = np.percentile(data_tmp,75)-np.percentile(data_tmp,25)
                data_obs_combined_outliers = { idate: data_obs_combined[idate] for idate in data_obs_combined.keys() if data_obs_combined[idate]['val'] >= med + iqr*iqr_to_apply }
                data_obs_combined          = { idate: data_obs_combined[idate] for idate in data_obs_combined.keys() if data_obs_combined[idate]['val'] <  med + iqr*iqr_to_apply }

                # if len(data_obs_combined_outliers) > 0:
                #     print('discard datapoints with "val" >= {:.4f} + {:.4f}*{:d}: {}'.format(
                #         med,iqr,iqr_to_apply,[ data_obs_combined_outliers[ii]['val'] for ii in data_obs_combined_outliers ]))

            # merge step 4: reduction due to outliers
            imergestep = 4
            nmergestep_vals[imergestep] += len(data_obs_combined)

            # count by org-type
            nmergestep_vals_org_types[org_type][imergestep] += len(data_obs_combined)

            
            # --------------------------------
            # 5. min number of datapoints
            # --------------------------------

            if len(data_obs_combined)>0:
                if len(data_obs_combined)<min_nobs:
                    data_obs_combined = {}
            
            # merge step 5: reduction due to minimum number of datapoints (min_nobs; e.g., 30)
            imergestep = 5
            nmergestep_vals[imergestep] += len(data_obs_combined)

            # count by org-type
            nmergestep_vals_org_types[org_type][imergestep] += len(data_obs_combined)

            # --------------------------------
            # 6. min number of datapoints above detection limit
            # --------------------------------

            if len(data_obs_combined)>0:
                nobs_above = np.sum([ data_obs_combined[ii]['remark'] != '<' for ii in data_obs_combined ])
                if nobs_above<min_nobs_not_detect_limit:
                    data_obs_combined = {}
            
            # merge step 6: reduction due to minimum number of datapoints above detection limit (min_nobs_not_detect_limit; e.g., 30)
            imergestep = 6
            nmergestep_vals[imergestep] += len(data_obs_combined)

            # count by org-type
            nmergestep_vals_org_types[org_type][imergestep] += len(data_obs_combined)

            # --------------------------------
            # 7. min number of years with observations
            # --------------------------------
            # just any years
            dates_all = list(data_obs_combined.keys())
            nyears=len(np.unique([ ii[0:4] for ii in dates_all ]))
            # years between 2000 and 2025
            #nyears=np.sum([ str(ii) in np.unique([ ii[0:4] for ii in dates_all ]) for ii in range(2000,2025) ])
            # years between 1980 and 2019
            #nyears=np.sum([ str(ii) in np.unique([ ii[0:4] for ii in dates_all ]) for ii in range(1980,2019) ])
            # years between 1980 and 2025
            nyears=np.sum([ str(ii) in np.unique([ ii[0:4] for ii in dates_all ]) for ii in range(1980,2025) ])
            # years between 1900 and 2200
            nyears=np.sum([ str(ii) in np.unique([ ii[0:4] for ii in dates_all ]) for ii in range(1900,2200) ])
            if nyears > min_years_with_obs:
                nstations_with_enough_data += 1

                if do_JSON:
                    if len(data_obs_combined)>0:
                        json_all_stations[station] = { 'nutrient_type': nutrient_type,
                                                       'lat': station_lat,
                                                       'lon': station_lon,
                                                       'data_obs_median': np.median([ data_obs_combined[ii]['val'] for ii in data_obs_combined]),
                                                       'data_obs': data_obs_combined }

                        # merge step 7: reduction due to minimum number of years w/ obs (min_years_with_obs; e.g., 0)
                        imergestep = 7
                        nmergestep_vals[imergestep] += len(data_obs_combined)

                        # count by org-type
                        nmergestep_vals_org_types[org_type][imergestep] += len(data_obs_combined)
                        
            else:
                if not(silent):
                    print("Station does only have {} years with observations which is smaller than minimum nmber of years specified (i.e., {}). Will be discarded in output.".format(nyears,min_years_with_obs))
                    
        print('Merged this many datapoints (can be multiple variables merged or multiple obs per day): {}'.format(tmp_nobs) )

        # write some stats to terminal
        print('')
        print('Total number of stations with data:                        {}'.format(len(stations)))
        print('Total number of stations with more than {} years with data: {}'.format(min_years_with_obs,nstations_with_enough_data))
        print('Total number of observations across these stations:        {} (~{:.1f}/station)'.format(
            np.sum([ len(json_all_stations[ii]['data_obs']) for ii in json_all_stations ]),
            np.sum([ len(json_all_stations[ii]['data_obs']) for ii in json_all_stations ])/nstations_with_enough_data))

        # write merge step total counts with names
        print('')
        print('Number of datapoints after merge steps:')
        for inmergestep_name,nmergestep_name in enumerate(nmergestep_names):
            print('{:>15s}: {:110s}: {:>8d} ({:>4.1f}%)'.format(nmergestep_name.split(':')[0],
                                                                    nmergestep_name.split(':')[1],
                                                                    nmergestep_vals[inmergestep_name],
                                                                    nmergestep_vals[inmergestep_name]*100.0/nmergestep_vals[0]))

        # print distribution of datapoints across org types and filters
        print('')
        print('Number of datapoints after each merge step per org-type:')
        for org_type in org_types:
            print('  {:>22s}: {}'.format(org_type,nmergestep_vals_org_types[org_type]))
        print('  {:>22s}: {}'.format('TOTAL',nmergestep_vals))
        filename_stats = os.path.join('..','data','step_3_merged_data',subfoldername,"{}_min-years-{}_stats.json".format(nutrient_type.replace(' ','-'),min_years_with_obs))
        nmergestep_vals_org_types['total'] = nmergestep_vals
        with open(filename_stats, 'w', encoding='utf-8') as ff:
            json.dump(nmergestep_vals_org_types, ff, ensure_ascii=False, indent=4)
        print("Wrote data to: {}".format(filename_stats))
        
        # write merged data
        if do_JSON:

            filename = os.path.join(data_subfoldername_out,'daily_concentration_{}_min-years-{}.json'.format(nutrient_type.replace(' ','-'),min_years_with_obs))
            with open(filename, 'w', encoding='utf-8') as ff:
                json.dump(json_all_stations, ff, ensure_ascii=False, indent=4)

            print('Wrote: {}'.format(filename))


