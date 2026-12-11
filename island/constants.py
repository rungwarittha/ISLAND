"""
Physical constants shared by every module.

One value per constant, used everywhere, so results do not depend on which
script computed them. (The older scripts mixed g = 9.81 and 9.80665, and
cp = 1004 and 1004.5.)
"""

G = 9.80665          # gravitational acceleration                 [m s-2]
RD = 287.04          # gas constant for dry air (WRF value)        [J kg-1 K-1]
CP = 1004.5          # specific heat of dry air at const. p        [J kg-1 K-1]
KAPPA = RD / CP      # Poisson exponent R_d / c_p                  [-]
P0 = 1.0e5           # reference pressure for potential temp.      [Pa]
T0_WRF = 300.0       # WRF base potential temperature; T = theta - T0_WRF [K]
EPS_V = 0.608        # (R_v / R_d - 1), virtual-temperature coefficient [-]
OMEGA_EARTH = 7.292e-5  # Earth's rotation rate                    [s-1]

# Pressure levels used by the level-based ingredients                [Pa]
P850 = 85000.0
P900 = 90000.0
P700 = 70000.0
