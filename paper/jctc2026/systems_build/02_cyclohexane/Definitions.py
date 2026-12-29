"""Some definitions for the pyFENEB examples.

dataPath : input files, the data/ folder next to these scripts. It is resolved
           from this file, so the examples run from the EasyHybrid copy whatever
           PDYNAMO3_HOME points to.
outPath  : generated files, under $PDYNAMO3_SCRATCH (created on demand).
"""

import os

from pCore          import TestScript_OutputDataPath
from pCore.Version  import __version__

# . Local name.
_name = os.path.join ( "addOns", "pyFENEB" )

# . Paths.
dataPath = os.path.join ( os.path.dirname ( os.path.abspath ( __file__ ) ), "data" )
# . TestScript_OutputDataPath creates only the last folder: create the parents first (scripts run outside the test runner).
os.makedirs ( os.path.join ( os.environ["PDYNAMO3_SCRATCH"], "examples-" + __version__, "addOns" ), exist_ok = True )
outPath  = TestScript_OutputDataPath ( _name )
