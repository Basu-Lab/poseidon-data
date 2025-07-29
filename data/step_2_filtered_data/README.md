# Datastream data: Step 2 data after filtering

The raw data are filtered applying script:

```
python 2_filter_raw_data_from_datastream.py
```

The following filters are applied in the specific order:
* Filter 1: filter out records where necessary entry (e.g.,
  'ResultValue', 'ResultUnit', 'ResultSampleFraction',
  'ResultValueType', and 'MethodSpeciation') is 'None' or ''
* Filter 2: make sure ResultDetectionCondition is set to None
* Filter 3: make sure ResultStatusID is set to be None, 'accepted', 'final', 'validated' —> ResultStatusID_notypes = ['preliminary', 'rejected'] 
* Filter 4: make sure units will be convertible —> ResultUnit_types =
  ["mg/L", "ug/L", "ug/m3", "ppm", "ppb"]; discard: None, 'None', "L", "mg/g", "mg/kg", "ug/g", "%", "umol/L", "mmol/L"
* Filter 5: make sure ResultSampleFraction is one of the specified ones —> ResultSampleFraction_types = ["filtered", "filtered, lab", "filtered, field", "unfiltered"]
* Filter 6: make sure ResultValueType is one of the specified ones
  (i.e., ‘actual’) —> ResultValueType_types  = ['actual']; discard:
  'blank corrected', 'calculated', 'control adjusted', 'estimated' 
* Filter 7: make sure MethodSpeciation is one of the specified ones
  (i.e., 'as N', 'as P', 'as NO2’) —> MethodSpeciation_types = ['as
  N', 'as NO2', 'as NO3', 'as P', 'as PO4'] --> Unit conversion is
  applied herein
* Filter 8: make sure ResultValue is > 0.0
* Filter 9: MonitoringLocationType_types = ['River/Stream']
* Filter 10: Data observed between 1980-01-01 and 2018-12-31
* Filter 11: Data less than upper limit (i.e., 100 mg/l) and then discard all values larger than mean+6*std-dev
