#! /usr/bin/env python
# -*- coding: utf-8 -*-

import argparse
import json
import sys
from pathlib import Path

import numpy as np

# Mapping nutrient types to their required variables exactly as the legacy script did
NUTRIENT_MAPPINGS = {
    'nitrate': [
        "Nitrite",
        "Inorganic nitrogen (nitrate and nitrite)",
        "Nitrate"
    ],
    'organic-nitrogen': ["Organic Nitrogen"],
    'total-nitrogen': ["Total Nitrogen, mixed forms"],
    'total-phosphorus': ["Total Phosphorus, mixed forms"],
    'orthophosphate': ["Orthophosphate"],
    'soluble-reactive-phosphorus': ["Soluble Reactive Phosphorus (SRP)"]
}

def main():
    parser = argparse.ArgumentParser(description="Legacy Merge filtered observations.")
    parser.add_argument("filtered_dir", type=Path, help="Path to the legacy filtered directory (e.g., data/2026-08-11_2/filtered_legacy/).")
    parser.add_argument("--min_years", type=int, default=0, help="Minimum number of years with data (Default: 0)")
    args = parser.parse_args()

    filtered_dir = args.filtered_dir
    if not filtered_dir.is_dir():
        print(f"Error: Directory '{filtered_dir}' does not exist.")
        sys.exit(1)

    # Setup output directory mirroring the new pipeline
    output_dir = filtered_dir.parent / "merged"
    output_dir.mkdir(exist_ok=True)

    silent = True
    min_years_with_obs = args.min_years
    min_nobs = 30
    min_nobs_not_detect_limit = 30
    iqr_to_apply = 6

    # MODIFICATION: Bypass the org_type DOI lookup dependency
    org_types = ['unknown']

    nmergestep_names = [
        'merge step 0: amount of (filtered) data points',
        'merge step 1: reduction due to only using certain filter types',
        'merge step 2: reduction due to multiple values per day --> use median',
        'merge step 3: reduction due to merging multiple solutes into one',
        'merge step 4: reduction due to outliers',
        'merge step 5: reduction due to minimum number of datapoints',
        'merge step 6: reduction due to minimum number of datapoints above detection limit',
        'merge step 7: reduction due to minimum number of years w/ obs'
    ]

    for nutrient_type, variables in NUTRIENT_MAPPINGS.items():
        print(f"\n------------------------------\nProcess nutrient type: {nutrient_type}\n------------------------------")

        # Load available data
        data = {}
        for variable in variables:
            safe_var_name = variable.replace(',', '').replace(' ', '_')
            filename_var = filtered_dir / f"{safe_var_name}_obs.json"
            if filename_var.exists():
                print(f"Read data from: {filename_var}")
                with open(filename_var, 'r', encoding='utf-8') as ff:
                    data[variable] = json.load(ff)
            else:
                print(f"Warning: {filename_var} not found. Skipping variable {variable}.")

        if not data:
            print(f"No data found for {nutrient_type}. Skipping.")
            continue

        key_col = 'Id'
        stations = []
        for variable in data.keys():
            tmp = [ii[key_col] for ii in data[variable]['value']]
            stations.extend(tmp)
        stations = np.unique(stations)
        print(f"Number of UNIQUE stations to process: {len(stations)}")

        json_all_stations = {}
        nstations_with_enough_data = 0
        tmp_nobs = 0

        nmergesteps = 8
        nmergestep_vals = [0 for _ in range(nmergesteps)]
        nmergestep_vals_org_types = {org_type: [0 for _ in range(nmergesteps)] for org_type in org_types}

        for istation, station in enumerate(stations):
            dates_all = []
            data_obs = {variable: {} for variable in data.keys()}
            station_lat, station_lon = None, None
            org_type = 'unknown' # Bypassed DOI lookup

            for variable in data.keys():
                nstations_var = len(data[variable]['value'])
                if nstations_var > 0:
                    idx_station = [ii for ii in range(nstations_var) if data[variable]['value'][ii][key_col] == station]
                    if len(idx_station) == 1:
                        idx_station = idx_station[0]
                    elif len(idx_station) == 0:
                        continue
                    else:
                        raise ValueError(f"Station {station} found multiple times.")

                    station_lat = data[variable]['value'][idx_station]['Latitude']
                    station_lon = data[variable]['value'][idx_station]['Longitude']

                    nobs = len(data[variable]['value'][idx_station]['observations'])
                    dates = [data[variable]['value'][idx_station]['observations'][jj]['ActivityStartDate'] for jj in range(nobs)]
                    obs = [data[variable]['value'][idx_station]['observations'][jj]['ResultValue'] for jj in range(nobs)]
                    filt = [data[variable]['value'][idx_station]['observations'][jj]['ResultSampleFraction'] for jj in range(nobs)]
                    limit = [data[variable]['value'][idx_station]['observations'][jj]['ResultDetectionCondition'] for jj in range(nobs)]

                    # Step 0
                    nmergestep_vals[0] += nobs
                    nmergestep_vals_org_types[org_type][0] += nobs

                    # Step 1: Filter hierarchy
                    for iidate, idate in enumerate(dates):
                        use_this = False
                        frac = filt[iidate].lower() if filt[iidate] else ""

                        if nutrient_type == 'nitrate':
                            if variable == 'Inorganic nitrogen (nitrate and nitrite)' and frac in ["filtered", "filtered, lab", "filtered, field", "dissolved", "unfiltered"]:
                                use_this = True
                            if variable == 'Nitrite' and frac in ["filtered", "filtered, lab", "filtered, field", "dissolved", "unfiltered"]:
                                use_this = True
                            if variable == 'Nitrate' and frac in ["filtered", "filtered, lab", "filtered, field", "dissolved", "unfiltered"]:
                                use_this = True
                        elif nutrient_type == 'organic-nitrogen' and variable == "Organic Nitrogen" and frac in ["unfiltered"]:
                            use_this = True
                        elif nutrient_type == 'total-nitrogen' and variable == "Total Nitrogen, mixed forms" and frac in ["unfiltered", "total"]:
                            use_this = True
                        elif nutrient_type == 'total-phosphorus' and variable == 'Total Phosphorus, mixed forms' and frac in ["unfiltered", "total"]:
                            use_this = True
                        elif nutrient_type == 'orthophosphate' and variable == 'Orthophosphate' and frac in ["filtered", "filtered, lab", "filtered, field", "dissolved"]:
                            use_this = True
                        elif nutrient_type == 'soluble-reactive-phosphorus' and variable == "Soluble Reactive Phosphorus (SRP)" and frac in ["filtered", "filtered, lab", "filtered, field", "dissolved"]:
                            use_this = True

                        if use_this:
                            if limit[iidate] in [
                                "Below Detection/Quantification Limit (Recovered)",
                                "Below Detection/Quantification Limit",
                                'Zero value set to median detection limit this method (Recovered)',
                                'Zero value set to median detection limit all methods (Recovered)',
                                "(Recovered)"
                            ]:
                                remark = '<'
                            else:
                                remark = ''
                            
                            if idate in data_obs[variable]:
                                data_obs[variable][idate].append({'val': obs[iidate], 'remark': remark})
                            else:
                                data_obs[variable][idate] = [{'val': obs[iidate], 'remark': remark}]

                            nmergestep_vals[1] += 1
                            nmergestep_vals_org_types[org_type][1] += 1

                    # Step 2: Daily median (Retaining the legacy bug where it grabs `rems[idx]`)
                    unique_dates = list(np.sort(list(data_obs[variable].keys())))
                    for idate in unique_dates:
                        tmp_nobs += len(data_obs[variable][idate])
                        vals = [ii['val'] for ii in data_obs[variable][idate]]
                        rems = [ii['remark'] for ii in data_obs[variable][idate]]
                        idx = np.argmin(np.abs(np.array(vals) - np.median(vals)))
                        data_obs[variable][idate] = {'val': np.median(vals), 'remark': rems[idx]}

                        nmergestep_vals[2] += 1
                        nmergestep_vals_org_types[org_type][2] += 1
                    
                    dates_all.extend(unique_dates)

            dates_all = np.sort(np.unique(dates_all))

            # Step 3: Combine Solutes
            data_obs_combined = {}
            for idate in dates_all:
                if nutrient_type == 'nitrate':
                    ivals = {vv: data_obs[vv][idate] for vv in data.keys() if idate in data_obs[vv]}
                    if 'Inorganic nitrogen (nitrate and nitrite)' in ivals:
                        data_obs_combined[idate] = data_obs['Inorganic nitrogen (nitrate and nitrite)'][idate]
                    elif 'Nitrate' in ivals:
                        if 'Nitrite' in ivals:
                            rem = '<' if (data_obs['Nitrate'][idate]['remark'] == '<' or data_obs['Nitrite'][idate]['remark'] == '<') else ''
                            data_obs_combined[idate] = {'val': data_obs['Nitrate'][idate]['val'] + data_obs['Nitrite'][idate]['val'], 'remark': rem}
                        else:
                            data_obs_combined[idate] = data_obs['Nitrate'][idate]
                else:
                    var_key = list(data.keys())[0]
                    if idate in data_obs[var_key]:
                        data_obs_combined[idate] = data_obs[var_key][idate]

            nmergestep_vals[3] += len(data_obs_combined)
            nmergestep_vals_org_types[org_type][3] += len(data_obs_combined)

            # Step 4: Outliers
            if len(data_obs_combined) > 0:
                data_tmp = [data_obs_combined[ii]['val'] for ii in data_obs_combined]
                med = np.median(data_tmp)
                iqr = np.percentile(data_tmp, 75) - np.percentile(data_tmp, 25)
                data_obs_combined = {idate: data_obs_combined[idate] for idate in data_obs_combined.keys() if data_obs_combined[idate]['val'] < med + iqr * iqr_to_apply}

            nmergestep_vals[4] += len(data_obs_combined)
            nmergestep_vals_org_types[org_type][4] += len(data_obs_combined)

            # Step 5: Min obs
            if len(data_obs_combined) < min_nobs:
                data_obs_combined = {}
            nmergestep_vals[5] += len(data_obs_combined)
            nmergestep_vals_org_types[org_type][5] += len(data_obs_combined)

            # Step 6: Min obs above limit
            if len(data_obs_combined) > 0:
                nobs_above = np.sum([data_obs_combined[ii]['remark'] != '<' for ii in data_obs_combined])
                if nobs_above < min_nobs_not_detect_limit:
                    data_obs_combined = {}
            nmergestep_vals[6] += len(data_obs_combined)
            nmergestep_vals_org_types[org_type][6] += len(data_obs_combined)

            # Step 7: Min years
            if len(data_obs_combined) > 0:
                dates_str = list(data_obs_combined.keys())
                nyears = len(np.unique([ii[0:4] for ii in dates_str]))
                if nyears > min_years_with_obs:
                    nstations_with_enough_data += 1
                    json_all_stations[station] = {
                        'nutrient_type': nutrient_type,
                        'lat': station_lat,
                        'lon': station_lon,
                        'data_obs_median': np.median([data_obs_combined[ii]['val'] for ii in data_obs_combined]),
                        'data_obs': data_obs_combined
                    }
                    nmergestep_vals[7] += len(data_obs_combined)
                    nmergestep_vals_org_types[org_type][7] += len(data_obs_combined)

        print(f"\nTotal stations with more than {min_years_with_obs} years with data: {nstations_with_enough_data}")

        # Save outputs
        filename = output_dir / f"daily_concentration_{nutrient_type}_min-years-{min_years_with_obs}.json"
        with open(filename, 'w', encoding='utf-8') as ff:
            json.dump(json_all_stations, ff, ensure_ascii=False, indent=4)
        print(f"Wrote merged data to: {filename}")

        filename_stats = output_dir / f"{nutrient_type}_min-years-{min_years_with_obs}_stats.json"
        nmergestep_vals_org_types['total'] = nmergestep_vals
        with open(filename_stats, 'w', encoding='utf-8') as ff:
            json.dump(nmergestep_vals_org_types, ff, ensure_ascii=False, indent=4)

if __name__ == "__main__":
    main()
