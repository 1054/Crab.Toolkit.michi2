#!/bin/bash
# 

#ls ../../

export PATH="$PATH:/Users/dzliu/Software/IDL/idl851/idl85/bin"
export IDL_PATH="/Users/dzliu/Software/IDL/idl851/idl85/lib/:+/Users/dzliu/Software/IDL/lib:."

idl << EOF
.r read_spec
.r makelibSED_FSPS_CSP
resolve_routine, 'read_spec', /COMPILE_FULL_FILE
makelibSED_FSPS_CSP
EOF

