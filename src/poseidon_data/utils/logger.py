import logging
import os
import sys


class ReportLogger:
    """
    A unified logger class that writes logs directly to a specified 
    data directory and a custom log file name.
    """
    def __init__(self, output_dir: str, log_filename: str = "report.log"):
        self.output_dir = output_dir
        self.log_filename = log_filename
        
        # Automatically handle directory creation (e.g., 'data/2026-05-22/raw')
        if not os.path.exists(self.output_dir):
            os.makedirs(self.output_dir)
            
        # Define the complete filepath for the log
        self.log_filepath = os.path.join(self.output_dir, self.log_filename)
        
        # Initialize standard logging framework using the filename as the unique logger name
        self.logger = logging.getLogger(self.log_filename)
        self.logger.setLevel(logging.INFO)
        
        # Prevent duplicate handlers if the logger is accessed multiple times
        if not self.logger.handlers:
            self._setup_handlers()

    def _setup_handlers(self):
        # Clean, scannable format: [Timestamp] [LEVEL] Message
        log_format = logging.Formatter(
            '[%(asctime)s] [%(levelname)s] %(message)s',
            datefmt='%Y-%m-%d %H:%M:%S'
        )

        # 1. Terminal Console Handler
        console_handler = logging.StreamHandler(sys.stdout)
        console_handler.setFormatter(log_format)
        self.logger.addHandler(console_handler)

        # 2. File Handler pointing exactly to your raw data path
        file_handler = logging.FileHandler(self.log_filepath, encoding='utf-8')
        file_handler.setFormatter(log_format)
        self.logger.addHandler(file_handler)

    def info(self, message: str):
        self.logger.info(message)

    def warning(self, message: str):
        self.logger.warning(message)

    def error(self, message: str, exc_info: bool = False):
        self.logger.error(message, exc_info=exc_info)