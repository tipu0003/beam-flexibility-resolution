"""Reproduce the single-profile extension. Default runs from the archived solutions."""
from run import call, sys
if __name__=='__main__':
    if '--ansys' in sys.argv:
        for name in ['scan_mapdl','scan_external','native']:
            call(name)
    for name in ['scan_power','stress','scan_audit','pivot_study','pivot_audit','matched','screen','spatial','scan_figure']:
        call(name)
