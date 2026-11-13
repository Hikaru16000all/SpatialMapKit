"""Resource-supervised crop registration."""
import sys

from .image_crop_registration import execute_registration, load_registration_config

if __name__ == "__main__":
    execute_registration(load_registration_config(sys.argv[1]))
