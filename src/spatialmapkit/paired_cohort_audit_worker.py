import sys
from .paired_cohort_operation import execute_cohort_audit, load_cohort_audit_config

if __name__ == "__main__":
    execute_cohort_audit(load_cohort_audit_config(sys.argv[1]))
