"""Unified file + console logger for poseidon-data pipeline steps."""

import logging
import sys
from pathlib import Path
from types import TracebackType


class ReportLogger:
    """Logger that writes formatted messages to a directory's log file and stdout.

    Loggers are keyed by the resolved log filepath so multiple pipeline steps
    writing to separate ``report.log`` files never collide.
    """

    def __init__(
        self,
        output_dir: Path | str,
        log_filename: str = "report.log",
        *,
        console: bool = True,
        level: int = logging.INFO,
    ) -> None:
        self.output_dir = Path(output_dir).resolve()
        self.log_filename = log_filename
        self.output_dir.mkdir(parents=True, exist_ok=True)

        self.log_filepath = (self.output_dir / self.log_filename).resolve()

        logger_name = f"poseidon_data.report.{self.log_filepath}"
        self.logger = logging.getLogger(logger_name)
        self.logger.setLevel(level)
        self.logger.propagate = False

        if not self.logger.handlers:
            self._setup_handlers(console=console)

    def _setup_handlers(self, *, console: bool = True) -> None:
        log_format = logging.Formatter(
            "[%(asctime)s] [%(levelname)s] %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S",
        )

        if console:
            console_handler = logging.StreamHandler(sys.stdout)
            console_handler.setFormatter(log_format)
            self.logger.addHandler(console_handler)

        file_handler = logging.FileHandler(self.log_filepath, encoding="utf-8")
        file_handler.setFormatter(log_format)
        self.logger.addHandler(file_handler)

    def debug(self, message: str) -> None:
        self.logger.debug(message)

    def info(self, message: str) -> None:
        self.logger.info(message)

    def warning(self, message: str) -> None:
        self.logger.warning(message)

    def error(self, message: str, exc_info: bool = False) -> None:
        self.logger.error(message, exc_info=exc_info)

    def close(self) -> None:
        """Flush, close, and detach all handlers associated with this logger."""
        for handler in list(self.logger.handlers):
            handler.flush()
            handler.close()
            self.logger.removeHandler(handler)

    def __enter__(self) -> "ReportLogger":
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_val: BaseException | None,
        exc_tb: TracebackType | None,
    ) -> None:
        self.close()
