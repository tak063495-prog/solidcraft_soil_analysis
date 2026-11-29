"""Select where a diagnostic run writes its evidence."""
import os
from pathlib import Path

OUT = Path(os.environ.get("P23_RESULTS", Path(__file__).resolve().parent))
