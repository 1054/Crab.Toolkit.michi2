"""Finding and running michi2-core, and reading what it writes.

The core is looked for where it is said to be (`MICHI2_CORE`, or the
`core` the functions take), then in the `build/` directory of a checkout,
then next to the Python modules (the binary an installed package carries),
then on the PATH.
"""

from ._find import BINARY, CoreNotFound, locate, repository_root
from ._run import CoreError, CoreRun, read_json, read_samples, run, write_json, write_spec

__all__ = ['BINARY', 'CoreNotFound', 'CoreError', 'CoreRun', 'locate', 'read_json', 'read_samples', 'repository_root', 'run', 'write_json', 'write_spec']
