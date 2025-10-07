# Datastream data: Step 1 data retrieval from Datastream

Folder holding sub-folders that contain raw data downloaded from
Datastream. Sub-folder names need to be dates in format YYYYMMDD. The
data in those folders will then subsequentky used to filter and
post-process. Downloading data once and using them subsequently
offline helps with reproducible and robust data processing pipelines.

File:
doi_raw_stations_orgtype.csv 
-- list of all DOIs of stations downloaded with their org-type defined
-- this was done by Meghan McLeod
-- Julie just provided the list of stations using:
   python datastream/src/post-processing/get_station_DOIs_raw_data.py
