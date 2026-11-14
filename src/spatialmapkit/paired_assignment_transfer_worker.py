import sys

from .paired_assignment_transfer import (
    load_assignment_transfer_config,
    transfer_completed_assignment,
)


if __name__ == "__main__":
    transfer_completed_assignment(load_assignment_transfer_config(sys.argv[1]))
