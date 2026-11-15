import sys
from .paired_cohort_operation import execute_cohort, load_cohort_config

if __name__ == "__main__":
    execute_cohort(load_cohort_config(sys.argv[1]))
