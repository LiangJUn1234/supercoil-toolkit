"""
Free-energy modelling and hat curve analysis for stretched supercoiled DNA.

This package implements the coexistence model of Marko, Phys Rev E 76, 021926
(2007), which describes a DNA molecule held at constant force and twisted, and
provides the tools needed to compare that model with magnetic-tweezers data.

Start with the graphical interface if you simply want numbers for an experiment:
run the launcher in the repository root. Start with the modules below if you are
writing your own analysis.

    guard    Parameter validation. Every number entering the model passes here
             first, so that a mistake produces one sentence of plain English
             rather than a traceback or a silent NaN.

    marko    The model itself. Free energy of the stretched and plectonemic
             states, the double-tangent construction that locates the buckling
             transition, torque, and the forward prediction of a hat curve.

    fitting  Recovering the plectonemic stiffness and the buckling point from a
             measured curve. Two estimators are provided; read that module's
             documentation before choosing, because they disagree systematically.

    design   Power analysis. How many tethers a planned comparison needs, and why
             pairing measurements matters far more than force or DNA length.

    io       Reading hat curve exports, with quality screening for records that
             contain no usable tether.

Every experiment-specific number lives in config.py at the repository root.
Nothing else should need editing for a new experiment.

References
    Marko JF, Phys Rev E 76, 021926 (2007)          the model
    Gao X et al., Phys Rev Lett 127, 028101 (2021)  measured elastic constants
    Rybenkov VV et al., Nucleic Acids Res 25, 1412 (1997)  effective diameter
    Balthrop D et al., PRX Life 4, 033002 (2026)    application
"""

from . import guard, marko, fitting, design, io   # noqa: F401

__version__ = '0.2.0'
