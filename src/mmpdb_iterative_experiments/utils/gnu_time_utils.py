"""Parse `/usr/bin/time -v` output into timing and memory metrics.

Moved verbatim from
``scripts/runtime_measurements/runtime+memory_per_dataset_ratio_count_percent.py``
so other benchmark scripts (e.g. the chembl35_add_one_molecule experiment's
collect script) parse GNU time output identically.
"""

import re
from typing import Dict

# Regex patterns for parsing /usr/bin/time output
REGEX_FOR_TIMING = re.compile(
    r"\s*User time \(seconds\):\s+(?P<user_time>[\d\.]+)"
    r"\s+System time \(seconds\):\s+(?P<system_time>[\d\.]+)"
    r"\s+Percent of CPU this job got:\s+(?P<cpu_percent>\d+)%"
    r"\s+Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s+(?P<elapsed_time>[\d:\.]+)"
)
REGEX_FOR_MEMORY = re.compile(r"\s*Maximum resident set size \(kbytes\):\s+(?P<max_resident_set_size>\d+)")

def parse_elapsed_time(elapsed_str: str) -> float:
    """
    Converts elapsed time string from /usr/bin/time to seconds.
    Handles formats: 'h:mm:ss', 'm:ss', or 's.ss'
    """
    parts = elapsed_str.split(':')
    if len(parts) == 3:  # h:mm:ss
        hours, minutes, seconds = parts
        return float(hours) * 3600 + float(minutes) * 60 + float(seconds)
    elif len(parts) == 2:  # m:ss
        minutes, seconds = parts
        return float(minutes) * 60 + float(seconds)
    else:  # s.ss
        return float(elapsed_str)

def extract_timing_info(std_err: str) -> Dict[str, float]:
    """
    Extracts timing and memory information from /usr/bin/time stderr output.
    Returns a dictionary with user_time, system_time, elapsed_time (all in seconds),
    and max_rss_gb (in GB).
    """
    timing_match = REGEX_FOR_TIMING.search(std_err)
    memory_match = REGEX_FOR_MEMORY.search(std_err)

    result = {
        'user_time': 0.0,
        'system_time': 0.0,
        'elapsed_time': 0.0,
        'max_rss_gb': 0.0
    }

    if timing_match:
        timing_data = timing_match.groupdict()
        result['user_time'] = float(timing_data['user_time'])
        result['system_time'] = float(timing_data['system_time'])
        result['elapsed_time'] = parse_elapsed_time(timing_data['elapsed_time'])
    else:
        print("Warning: Could not parse timing information from /usr/bin/time output")

    if memory_match:
        memory_data = memory_match.groupdict()
        # Convert from kibibytes to GB
        result['max_rss_gb'] = float(memory_data['max_resident_set_size']) * 1024 / (1000 ** 3)
    else:
        print("Warning: Could not parse memory information from /usr/bin/time output")

    return result
