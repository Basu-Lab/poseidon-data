import pandas as pd

class BaseDataFilter:
    """Base framework for cleaning and filtering raw DataStream variables."""
    
    def __init__(self, variable_name: str, logger=None):
        self.variable_name = variable_name
        self.logger = logger
        
        # Universal validation categories from your configuration
        self.accepted_fractions = ["filtered", "filtered, lab", "filtered, field", "unfiltered", "dissolved", "total"]
        self.rejected_statuses = ['rejected']
        self.accepted_value_types = ['actual']

    def _log(self, msg: str):
        if self.logger:
            self.logger.info(msg)
        else:
            print(msg)

    def common_cleaning(self, df: pd.DataFrame) -> pd.DataFrame:
        """Applies universal DataStream quality filters using vectorized Pandas steps."""
        if df.empty:
            return df

        initial_count = len(df)

        # Filter 1 & 3: Drop invalid record statuses and explicitly missing critical features
        if 'ResultStatusID' in df.columns:
            df = df[~df['ResultStatusID'].str.lower().isin(self.rejected_statuses)]
            
        critical_cols = ['ResultValue', 'ResultUnit', 'ResultSampleFraction', 'ResultValueType', 'MethodSpeciation']
        existing_cols = [c for c in critical_cols if c in df.columns]
        df = df.dropna(subset=existing_cols)

        # Filter 5: Sample Fraction validation
        if 'ResultSampleFraction' in df.columns:
            df = df[df['ResultSampleFraction'].str.lower().isin(self.accepted_fractions)]

        # Filter 6: Value Type validation
        if 'ResultValueType' in df.columns:
            df = df[df['ResultValueType'].str.lower().isin(self.accepted_value_types)]

        self._log(f"   Common cleaning completed. Retained {len(df)} / {initial_count} rows.")
        return df

    def specific_cleaning(self, df: pd.DataFrame) -> pd.DataFrame:
        """Custom transformation gateway implemented by individual child variable classes."""
        return df