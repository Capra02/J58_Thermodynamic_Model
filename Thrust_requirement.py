import math
import numpy as np

def thrust_requirement(Mach_number,velocity,density,fuel_mass,n_engines):
    """Calculate the thrust requirements for the flight condition"""

    pitch =
    WFI = math.degrees(1.2)
    AoC =  # Angle of current
    AoA = pitch - WFI - AoC   # Angle of attack


    empty_mass = 27215.5422 # kg
    total_mass = empty_mass + fuel_mass
    weight = np.array([ 0 , -total_mass * 9.81 ])

    wing_surface = 149.1093792 # m^2
    c_l = # TODO, interpolate the graphic function
    lift_value =  (density * velocity**2)/2 * wing_surface * c_l
    L_D = # TODO, interpolate function
    drag_value = lift_value / L_D
    lift = np.array([lift_value * math.cos(math.pi/2 + AoC), lift_value * math.sin(math.pi /2 + AoC)])
    drag = np.array([drag_value * math.cos(math.pi + AoC), drag_value * math.sin(math.pi + AoC)])

    thrust = - (weight + drag + lift)
    thrust_request = math.sqrt( (thrust[0,0])**2 + (thrust[0,1])**2)
    return thrust_request
