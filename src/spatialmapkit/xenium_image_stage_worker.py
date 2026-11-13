import sys
from .xenium_image_stage import execute_image_stage, load_image_stage_config

if __name__ == "__main__":
    execute_image_stage(load_image_stage_config(sys.argv[1]))
