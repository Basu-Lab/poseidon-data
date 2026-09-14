#! /usr/bin/env python
# -*- coding: utf-8 -*-

import argparse
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from tqdm import tqdm

# Legacy variables mapping to map new file naming convention to legacy expected strings
VARIABLE_MAP = {
    'inorganic-nitrogen-ammonia-nitrate-and-nitrite': 'Inorganic nitrogen (ammonia, nitrate and nitrite)',
    'inorganic-nitrogen-nitrate-and-nitrite': 'Inorganic nitrogen (nitrate and nitrite)',
    'nitrate': 'Nitrate',
    'nitrite': 'Nitrite',
    'organic-nitrogen': 'Organic Nitrogen',
    'organic-phosphorus': 'Organic phosphorus',
    'orthophosphate': 'Orthophosphate',
    'soluble-reactive-phosphorus-srp': 'Soluble Reactive Phosphorus (SRP)',
    'total-nitrogen-mixed-forms': 'Total Nitrogen, mixed forms',
    'total-phosphorus-mixed-forms': 'Total Phosphorus, mixed forms'
}

silent = True
filter_11_method = 'after-merge'   

# Allowed filter categories
ResultSampleFraction_types = [
    "filtered", "filtered, lab", "filtered, field", "unfiltered", 
    "dissolved", "total"
]
ResultDetectionCondition_types = [
    '', '(Recovered)', 'Above Detection/Quantification Limit', 
    'Below Detection/Quantification Limit', 'Below Detection/Quantification Limit (Recovered)',
    'Zero value set to median detection limit this method (Recovered)',
    'Zero value set to median detection limit all methods (Recovered)',
    'Detected Not Quantified', 'Not Detected', 'Not Reported',
    'Unable to Measure', 'Present Below Quantification Limit', None
]
ResultUnit_types       = ["mg/L", "ug/L", "ug/m3", "ppm", "ppb", "umol/L", "mmol/L"]
ResultStatusID_notypes = ['rejected']
ResultValueType_types  = ['actual']
MethodSpeciation_types = ['as N', 'as NO2', 'as NO3', 'as P', 'as PO4']

MonitoringLocationType_types_all = [
    'Lake/Pond', 'Atmosphere', 'Canal Drainage', 'Canal Irrigation', 'Canal Transport', 
    'Estuary', 'Great Lake', 'Lake/Pond', 'Ocean', 'Pond-Stormwater', 'Reservoir', 
    'River/Stream', 'Storm Sewer', 'Spring', 'Unspecified', 'Wetland'
]
MonitoringLocationType_types = ['River/Stream']
MonitoringLocationType_count = [0 for _ in range(len(MonitoringLocationType_types_all))]

# MODIFICATION: Expanded date range to include 2026+
daterange_start = '1980-01-01'
daterange_end   = '2099-12-31' 

def data_unit_conversion(data, variable):
    ndata = len(data)
    for idata in range(ndata):
        data[idata]['ResultValue'] = float(data[idata]['ResultValue'])
        # [Legacy unit conversion logic remains exactly the same - shortened for brevity]
        if data[idata]['ResultUnit'] != "mg/L":
            if (data[idata]['ResultUnit'] == "ug/L"):
                data[idata]['ResultValue'] /= 1000.
                data[idata]['ResultUnit'] = "mg/L"
            elif (data[idata]['ResultUnit'] == "ug/m3"):
                data[idata]['ResultValue'] /= 1000000.
                data[idata]['ResultUnit'] = "mg/L"
            elif (data[idata]['ResultUnit'] == "ppm"):
                data[idata]['ResultValue'] *= 1.
                data[idata]['ResultUnit'] = "mg/L"
            elif (data[idata]['ResultUnit'] == "ppb"):
                data[idata]['ResultValue'] /= 1000.
                data[idata]['ResultUnit'] = "mg/L"
            elif (data[idata]['ResultUnit'] == "umol/L"):
                if (variable in ["Orthophosphate", "Soluble Reactive Phosphorus (SRP)", "Total Phosphorus, mixed forms"]):
                    if data[idata]['MethodSpeciation'] == 'as PO4':
                        data[idata]['ResultValue'] *= (94.971 / 1000.)
                    elif data[idata]['MethodSpeciation'] == 'as P':
                        data[idata]['ResultValue'] *= (30.97 / 1000.)
                    elif data[idata]['MethodSpeciation'] == '':
                        data[idata]['ResultValue'] = -9999.0 
                    data[idata]['ResultUnit'] = "mg/L"
                elif (variable in ["Total Nitrogen, mixed forms", "Nitrite", "Nitrate", "Inorganic nitrogen (nitrate and nitrite)"]):
                    if data[idata]['MethodSpeciation'] == 'as NO2':
                        data[idata]['ResultValue'] *= (46.005 / 1000.)
                    elif data[idata]['MethodSpeciation'] == 'as NO3':
                        data[idata]['ResultValue'] *= (62.004 / 1000.)
                    elif data[idata]['MethodSpeciation'] == 'as N':
                        data[idata]['ResultValue'] *= (14.0067 / 1000.)
                    elif data[idata]['MethodSpeciation'] == '':
                        data[idata]['ResultValue'] = -9999.0
                    data[idata]['ResultUnit'] = "mg/L"
            elif (data[idata]['ResultUnit'] == "mmol/L"):
                if (variable in ["Orthophosphate", "Soluble Reactive Phosphorus (SRP)", "Total Phosphorus, mixed forms"]):
                    if data[idata]['MethodSpeciation'] == 'as PO4':
                        data[idata]['ResultValue'] *= (94.971 / 1000. / 1000.)
                    elif data[idata]['MethodSpeciation'] == 'as P':
                        data[idata]['ResultValue'] *= (30.97 / 1000. / 1000.)
                    elif data[idata]['MethodSpeciation'] == '':
                        data[idata]['ResultValue'] = -9999.0
                    data[idata]['ResultUnit'] = "mg/L"
                elif (variable in ["Total Nitrogen, mixed forms", "Nitrite", "Nitrate", "Inorganic nitrogen (nitrate and nitrite)"]):
                    if data[idata]['MethodSpeciation'] == 'as NO2':
                        data[idata]['ResultValue'] *= (46.005 / 1000. / 1000.)
                    elif data[idata]['MethodSpeciation'] == 'as NO3':
                        data[idata]['ResultValue'] *= (62.004 / 1000. / 1000.)
                    elif data[idata]['MethodSpeciation'] == 'as N':
                        data[idata]['ResultValue'] *= (14.0067 / 1000. / 1000.)
                    elif data[idata]['MethodSpeciation'] == '':
                        data[idata]['ResultValue'] = -9999.0
                    data[idata]['ResultUnit'] = "mg/L"
    return data

def data_unify_speciation(data, ignore_unknown=False):
    ndata = len(data)
    for idata in range(ndata):
        if data[idata]['MethodSpeciation'] == "as N":
            data[idata]['ResultValue'] *= 1.0
            data[idata]['MethodSpeciation'] = "as N"
        elif data[idata]['MethodSpeciation'] == "as NO2":
            data[idata]['ResultValue']      *= 0.304
            data[idata]['MethodSpeciation'] = "as N"
        elif data[idata]['MethodSpeciation'] == "as NO3":
            data[idata]['ResultValue']      *= 0.225
            data[idata]['MethodSpeciation'] = "as N"
        elif data[idata]['MethodSpeciation'] == "as P":
            data[idata]['ResultValue']      *= 1.0
            data[idata]['MethodSpeciation'] = "as P"
        elif data[idata]['MethodSpeciation'] == "as PO4":
            data[idata]['ResultValue']      *= 0.326
            data[idata]['MethodSpeciation'] = "as P"
    return data


def main():
    parser = argparse.ArgumentParser(description="Legacy Filter raw observations.")
    parser.add_argument("path_csv", type=str, help="Path to the raw observations .csv file.")
    args = parser.parse_args()

    path_csv = Path(args.path_csv)
    if not path_csv.is_file():
        print(f"Error: File '{path_csv}' does not exist.")
        sys.exit(1)

    # Output paths (mirroring new pipeline output structure)
    output_dir = path_csv.parent.parent / "filtered"
    output_dir.mkdir(exist_ok=True)
    figures_dir = output_dir / "figures"
    figures_dir.mkdir(exist_ok=True)

    # Infer variable
    stem = path_csv.stem.replace("observations_", "").replace("Observations_for_variable_", "")
    variable = VARIABLE_MAP.get(stem, stem)
    print(f"Working on variable: {variable}")

    # Load locations
    # Assume it lives next to observations file
    loc_file = path_csv.parent / f"locations_{stem}.csv"
    if not loc_file.exists():
        loc_file = path_csv.parent / f"Locations_for_variable_{stem}.csv"
    if not loc_file.exists():
        raise FileNotFoundError(f"Could not find locations file at {loc_file}")

    data_loc = {'value': []}
    with open(loc_file, 'r', encoding='utf-8') as ff:
        csv_reader = csv.DictReader(ff)
        data_loc['value'] = [row for row in csv_reader]
        
    # Deduplicate locations
    IDs = [idata_loc['Id'] for idata_loc in data_loc['value']]
    IDs_unique = list(np.unique(IDs))
    tmp = []
    for ii in IDs_unique:
        tmp.append(data_loc['value'][IDs.index(ii)])
    data_loc['value'] = tmp
    nstations = len(data_loc['value'])
    print(f"Number of stations: {nstations}")

    for idata_loc in data_loc['value']:
        if idata_loc['MonitoringLocationType'] in MonitoringLocationType_types_all:
            idx = MonitoringLocationType_types_all.index(idata_loc['MonitoringLocationType'])
            MonitoringLocationType_count[idx] += 1

    # Load observations
    data_obs_raw = {}
    with open(path_csv, 'r', encoding='utf-8') as ff:
        csv_reader = csv.DictReader(ff)
        for row in csv_reader:
            if row['Id'] not in data_obs_raw:
                data_obs_raw[row['Id']] = row
    only_data_with_obs = list(data_obs_raw.values())
    print(f"Loaded {len(only_data_with_obs)} observations.")

    # MODIFICATION: Bypass the org_type DOI lookup dependency
    org_types = ['unknown']
    lookup_org_type_by_DOI = {ii['DOI']: 'unknown' for ii in only_data_with_obs}

    # Detection Limits lookup extraction
    csvfile = figures_dir / f"detection_limit_info_{variable.replace(',', '').replace(' ', '_')}.csv"
    df = pd.DataFrame([[ii['ResultAnalyticalMethodName'].strip(), ii['ResultDetectionQuantitationLimitMeasure'], ii['ResultDetectionQuantitationLimitUnit'], ii['MethodSpeciation']]
                           for ii in only_data_with_obs if ii['ResultDetectionQuantitationLimitMeasure'] != ''],
                      columns=['ResultAnalyticalMethodName','ResultDetectionQuantitationLimitMeasure','ResultDetectionQuantitationLimitUnit','MethodSpeciation'])
    df.insert(0, "variable", variable)
    df_select = df.rename(columns={'ResultDetectionQuantitationLimitMeasure': 'ResultValue', 'ResultDetectionQuantitationLimitUnit': 'ResultUnit'})
    df_select = df_select[df_select['ResultUnit'].isin(ResultUnit_types)]
    df_select = df_select.to_dict(orient='records')
    df_select = data_unit_conversion(df_select, variable)
    df_select = data_unify_speciation(df_select, ignore_unknown=True)
    df_select = pd.DataFrame(df_select)
    df_select.to_csv(csvfile, index=False)

    lookup_detection_limit_variable_all_obs = pd.read_csv(csvfile)
    lookup_detection_limit_variable_median_per_method_and_speciation = (
        lookup_detection_limit_variable_all_obs.groupby(["variable", "ResultAnalyticalMethodName", "MethodSpeciation"])["ResultValue"]
          .agg(median="median", count="count").reset_index()
    ).sort_values(by=["variable", "ResultAnalyticalMethodName", "MethodSpeciation"]).reset_index(drop=True)

    lookup_detection_limit_variable_median_per_speciation = (
        lookup_detection_limit_variable_all_obs.groupby(["variable", "MethodSpeciation"])["ResultValue"]
          .agg(median="median", count="count").reset_index()
    ).sort_values(by=["variable", "MethodSpeciation"]).reset_index(drop=True)

    # Legacy filtering loop
    count_obs = 0
    count_stations_w_obs = 0
    count_filter_type = np.array([0 for _ in range(len(ResultSampleFraction_types))])
    data_to_save = {'value': []}
    nfilters = 12
    nfilter_vals = [0 for _ in range(nfilters)]
    nfilter_vals_org_types = {org_type: [0 for _ in range(nfilters)] for org_type in org_types}

    for iistation, istation in enumerate(tqdm(data_loc['value'], desc="Filtering data", ascii=True)):
        station_id = istation['Id']
        station_orgtype = lookup_org_type_by_DOI.get(istation['DOI'], 'unknown')

        only_data_with_obs_istation0 = [ii for ii in only_data_with_obs if ii['LocationId'] == station_id]
        ifilter = 0
        nfilter_vals[ifilter] += len(only_data_with_obs_istation0)
        nfilter_vals_org_types[station_orgtype][ifilter] += len(only_data_with_obs_istation0)

        only_data_with_obs_istation1 = [ii for ii in only_data_with_obs_istation0 if (
            ii['ResultValue'] is not None and ii['ResultValue'] != 'None' and
            ii['ResultUnit'] is not None and ii['ResultUnit'] != 'None' and
            ii['ResultSampleFraction'] is not None and ii['ResultValueType'] is not None and
            ii['MethodSpeciation'] is not None
        )]
        ifilter += 1
        nfilter_vals[ifilter] += len(only_data_with_obs_istation1)

        for ii in only_data_with_obs_istation1:
            if ii['ResultDetectionCondition'] == 'Below Detection/Quantification Limit':
                if ii['ResultDetectionQuantitationLimitMeasure'] != '' and ii['ResultDetectionQuantitationLimitUnit'] != '':
                    ii['ResultValue'] = float(ii['ResultDetectionQuantitationLimitMeasure'])
                    ii['ResultUnit'] = ii['ResultDetectionQuantitationLimitUnit']
                    ii['ResultDetectionCondition'] = 'Below Detection/Quantification Limit (Recovered)'
                else:
                    pass # Legacy script hit 'stop' here. Bypassing for script safety.

            if ii['ResultValue'] != '':
                if float(ii['ResultValue']) == 0.0:
                    if ii['ResultDetectionQuantitationLimitMeasure'] != '' and ii['ResultDetectionQuantitationLimitUnit'] != '':
                        ii['ResultValue'] = float(ii['ResultDetectionQuantitationLimitMeasure'])
                        ii['ResultUnit'] = ii['ResultDetectionQuantitationLimitUnit']
                        ii['ResultDetectionCondition'] = '(Recovered)'
                    else:
                        ilookup = lookup_detection_limit_variable_median_per_method_and_speciation[
                            (lookup_detection_limit_variable_median_per_method_and_speciation['variable'] == variable) &
                            (lookup_detection_limit_variable_median_per_method_and_speciation['ResultAnalyticalMethodName'].str.contains(re.escape(ii['ResultAnalyticalMethodName']), case=False, na=False, regex=True)) &
                            (lookup_detection_limit_variable_median_per_method_and_speciation['MethodSpeciation'] == ii['MethodSpeciation'][0:4])
                        ]
                        if len(ilookup) == 1:
                            ii['ResultValue'] = ilookup['median'].values[0]
                            ii['MethodSpeciation'] = ilookup['MethodSpeciation'].values[0]
                            ii['ResultAnalyticalMethodName'] = ilookup['ResultAnalyticalMethodName'].values[0]
                            ii['ResultUnit'] = 'mg/L'
                            ii['ResultDetectionQuantitationLimitUnit'] = 'mg/L'
                            ii['ResultDetectionQuantitationLimitMeasure'] = ilookup['median'].values[0]
                            ii['ResultDetectionCondition'] = 'Zero value set to median detection limit this method (Recovered)'
                        else:
                            if ii['MethodSpeciation'] in ['', 'as Unspecified', 'of Organic N']:
                                if variable in ["Soluble Reactive Phosphorus (SRP)", "Orthophosphate", "Total Phosphorus, mixed forms"]:
                                    ii['MethodSpeciation'] = 'as P'
                                elif variable in ["Organic Nitrogen", "Total Nitrogen, mixed forms", "Nitrite", "Inorganic nitrogen (nitrate and nitrite)", "Nitrate"]:
                                    ii['MethodSpeciation'] = 'as N'
                            
                            ilookup = lookup_detection_limit_variable_median_per_speciation[
                                (lookup_detection_limit_variable_median_per_speciation['variable'] == variable) &
                                (lookup_detection_limit_variable_median_per_speciation['MethodSpeciation'] == ii['MethodSpeciation'][0:4])
                            ]
                            if len(ilookup) == 1:
                                ii['ResultValue'] = ilookup['median'].values[0]
                                ii['MethodSpeciation'] = ilookup['MethodSpeciation'].values[0]
                                ii['ResultAnalyticalMethodName'] = 'any method (Recovered)'
                                ii['ResultUnit'] = 'mg/L'
                                ii['ResultDetectionQuantitationLimitUnit'] = 'mg/L'
                                ii['ResultDetectionQuantitationLimitMeasure'] = ilookup['median'].values[0]
                                ii['ResultDetectionCondition'] = 'Zero value set to median detection limit all methods (Recovered)'
                                
        only_data_with_obs_istation2 = [ii for ii in only_data_with_obs_istation1 if ii['ResultDetectionCondition'] in [
            None, '(Recovered)', 'Below Detection/Quantification Limit (Recovered)',
            'Zero value set to median detection limit this method (Recovered)',
            'Zero value set to median detection limit all methods (Recovered)', ''
        ]]
        ifilter += 1
        nfilter_vals[ifilter] += len(only_data_with_obs_istation2)

        only_data_with_obs_istation3 = [ii for ii in only_data_with_obs_istation2 if ii['ResultStatusID'] not in ResultStatusID_notypes]
        ifilter += 1
        nfilter_vals[ifilter] += len(only_data_with_obs_istation3)

        only_data_with_obs_istation4 = [ii for ii in only_data_with_obs_istation3 if ii['ResultUnit'] in ResultUnit_types]
        ifilter += 1
        nfilter_vals[ifilter] += len(only_data_with_obs_istation4)
        only_data_with_obs_istation4 = data_unit_conversion(only_data_with_obs_istation4, variable)

        only_data_with_obs_istation5 = [ii for ii in only_data_with_obs_istation4 if ii['ResultSampleFraction'].lower() in ResultSampleFraction_types]
        ifilter += 1
        nfilter_vals[ifilter] += len(only_data_with_obs_istation5)

        only_data_with_obs_istation6 = [ii for ii in only_data_with_obs_istation5 if ii['ResultValueType'].lower() in ResultValueType_types]
        ifilter += 1
        nfilter_vals[ifilter] += len(only_data_with_obs_istation6)

        only_data_with_obs_istation7 = [ii for ii in only_data_with_obs_istation6 if ii['MethodSpeciation'] in MethodSpeciation_types]
        ifilter += 1
        nfilter_vals[ifilter] += len(only_data_with_obs_istation7)
        only_data_with_obs_istation7 = data_unify_speciation(only_data_with_obs_istation7)

        only_data_with_obs_istation8 = [ii for ii in only_data_with_obs_istation7 if float(ii['ResultValue']) > 0.0]
        ifilter += 1
        nfilter_vals[ifilter] += len(only_data_with_obs_istation8)

        station_info = [[ii for ii in data_loc['value'] if ii['Id'] == jj['LocationId']] for jj in only_data_with_obs_istation8]
        idx = [ss[0]['MonitoringLocationType'] in MonitoringLocationType_types for ss in station_info]
        only_data_with_obs_istation9 = list(np.array(only_data_with_obs_istation8)[idx])
        ifilter += 1
        nfilter_vals[ifilter] += len(only_data_with_obs_istation9)

        only_data_with_obs_istation10 = [ii for ii in only_data_with_obs_istation9 if daterange_start <= ii['ActivityStartDate'] <= daterange_end]
        ifilter += 1
        nfilter_vals[ifilter] += len(only_data_with_obs_istation10)

        # Legacy Outlier Filtering placeholder (Filter 11)
        only_data_with_obs_istation11 = only_data_with_obs_istation10

        if len(only_data_with_obs_istation11) != 0:
            count_obs += len(only_data_with_obs_istation11)
            count_stations_w_obs += 1
            tmp = istation
            tmp['observations'] = only_data_with_obs_istation11
            data_to_save['value'].append(tmp)

    # Save to file
    out_filename = output_dir / f"{variable.replace(',', '').replace(' ', '_')}_obs.json"
    with open(out_filename, 'w', encoding='utf-8') as ff:
        json.dump(data_to_save, ff, ensure_ascii=False, indent=4)
        
    stats_filename = output_dir / f"{variable.replace(',', '').replace(' ', '_')}_stats.json"
    nfilter_vals_org_types['total'] = nfilter_vals
    with open(stats_filename, 'w', encoding='utf-8') as ff:
        json.dump(nfilter_vals_org_types, ff, ensure_ascii=False, indent=4)

    print(f"\nLegacy script complete. Results saved to: {output_dir}")

if __name__ == "__main__":
    main()
