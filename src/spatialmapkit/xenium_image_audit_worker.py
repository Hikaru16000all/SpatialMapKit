import sys
from .xenium_image_audit import execute_image_audit, load_image_audit_config

if __name__ == "__main__":
    execute_image_audit(load_image_audit_config(sys.argv[1]))
