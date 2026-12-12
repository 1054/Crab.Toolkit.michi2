"""michi2: fitting a sum of templates from libraries to an observation.

The core (C++) does the fitting: `michi2.core` finds and runs it. The
adapters (`michi2.adapters`) prepare an observation and the libraries for one
kind of fit -- a spectral energy distribution or a molecular line ladder --
and turn what the core found into physical quantities, tables and plots.
`michi2.config` reads the YAML file that describes a fit, and `michi2.lib`
reads and writes the formats of a library; `michi2.makelib` makes the
libraries from recipes (RADEX over a grid for line ladders).
"""

__version__ = '1.0.0.dev0'

__all__ = ['__version__']
