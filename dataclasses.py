from dataclasses import dataclass


@dataclass
class FlowState:
    """Base result for any fluid flow station"""
    T: float      # Total temperature [K]
    P: float      # Total pressure [Pa]
    H: float      # Total enthalpy [J/kg]
    t: float      # Static temperature [K]
    p: float      # Static pressure [Pa]
    h: float      # Static enthalpy [J/kg]
    d: float      # Density [kg/m^3]
    M: float      # Mach number
    a: float      # Speed of sound [m/s]
    v: float      # Velocity [m/s]


@dataclass
class ThermoState(FlowState):
    """Properties of rotating machines"""
    dH: float     # Enthalpy change [J/kg]
    eta_is: float # Isoentropic efficiency


@dataclass
class CombustionState(FlowState):
    """Combustion chamber properties"""
    f: float      # Fuel-to-air ratio
