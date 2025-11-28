# Datastream data: Step 3 data after merging

The filtered data are merged applying script:

```
python 3_merge_filtered_data.py --nutrient_type 'nitrogen,total phosphorus,dissolved phosphorus' --min_years_with_obs 0 --version=<name of subfolder in data/step_2_filtered_data>
```


20250729 -- initial version when we moved to GitHub
20250810 -- remove 2018 data period limit (?)
20250813 -- merge data pull from 20240117 and 20250808
20250910 -- redoing flowchart for handling nitrate, TN (new), TP, and Orthophosphate
20250911 -- including data points below detection limit
20251014 -- same as 20250911; just getting stats such that can be used for publication plot
