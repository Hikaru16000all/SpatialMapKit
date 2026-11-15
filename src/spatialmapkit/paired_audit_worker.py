import sys
from .paired_audit_operation import execute_paired_audit, load_paired_audit_config

if __name__ == "__main__":
    execute_paired_audit(load_paired_audit_config(sys.argv[1]))
