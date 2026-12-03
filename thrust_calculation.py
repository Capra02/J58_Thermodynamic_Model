import math
from project_dataclasses import dataclass


@dataclass
class ThrustRequirement:
    """Aircraft-side data at the solved flight condition (table C of the specs)."""
    thrust_per_engine: float  # required thrust per engine [N]
    angle_of_attack: float    # AoA [deg]
    angle_of_climb: float     # AoC [deg] (flight-path angle = climb angle input)
    L_over_D: float           # lift-to-drag ratio at the solution [-]
    lift_coefficient: float   # CL at the solution [-]


def thrust_requirement(mach_number, ground_effect, climb_angle_deg, velocity, density, fuel_mass, n_engines):
    """
    Calculate the thrust requirement and the angle of attack at the given
    flight condition.

    The vertical equation is solved for AoA by bisection; thrust follows from
    the horizontal equation.

    Returns:
        ThrustRequirement with thrust_per_engine [N], angle_of_attack [deg],
        angle_of_climb [deg], L_over_D [-] and lift_coefficient [-]
    """
    WFI = math.radians(1.2)          # wing incidence angle [rad]
    gamma = math.radians(climb_angle_deg)

    empty_mass = 27215.5422          # kg
    total_mass = empty_mass + fuel_mass
    W = total_mass * 9.81            # weight [N]

    wing_surface = 149.1093792       # m^2
    q = 0.5 * density * velocity**2  # dynamic pressure [Pa]

    def lift_coefficient(mach_number, angle_of_attack_deg, ground_effect: bool):
        """Lift coefficient as a function of angle of attack in degrees."""
        if ground_effect:
            c_l = 0.07589285714285715 * angle_of_attack_deg - 0.06071428571428572
        else:
            if mach_number < 0.3:
                c_l = 0.05405405405405406 * angle_of_attack_deg - 0.06486486486486487
            elif mach_number <= 2.5:
                cl_min = 0.05405405405405406 * angle_of_attack_deg - 0.06486486486486487
                cl_max = 0.034482758620689655 * angle_of_attack_deg - 0.006896551724137931
                c_l = (cl_min * (2.5 - mach_number) + cl_max * (mach_number - 0.3)) / 2.2
            else:
                cl_min = 0.034482758620689655 * angle_of_attack_deg - 0.006896551724137931
                cl_max = 0.02882882882882883 * angle_of_attack_deg
                c_l = (cl_min * (3.25 - mach_number) + cl_max * (mach_number - 2.5)) / 0.75
        return c_l

    def max_efficiency(mach):
        """Approximated from graph"""
        if mach < 1:
            efficiency = 11.5
        else:
            efficiency = 6.5
        return efficiency

    def forces(AoA_rad):
        """Return L, D, theta for a given AoA [rad]."""
        lift = q * wing_surface * lift_coefficient(mach_number, math.degrees(AoA_rad), ground_effect)
        efficiency = max_efficiency(mach_number)
        drag = lift / efficiency
        pitch = gamma + AoA_rad + WFI  # pitch angle [rad]
        return lift, drag, pitch

    def vertical_residual(AoA_rad):
        """
        Residual of the vertical equilibrium (should be 0 at N=0):

        Calculated by dividing the force balance in the y direction and the x direction.
        """
        L, D, theta = forces(AoA_rad)
        return ( (D * math.cos(gamma) + L * math.sin(gamma) ) * math.tan(theta)
                 - ( W + D * math.sin(gamma) - L * math.cos(gamma) ) )

    # Bisection search for AoA in [0, 30] degrees
    AoA_low = math.radians(0.0)
    AoA_high = math.radians(30.0)
    f_low = vertical_residual(AoA_low)
    f_high = vertical_residual(AoA_high)

    if f_low * f_high > 0:
        raise ValueError(
            "Cannot find AoA in [0, 30] deg: vertical residual does not change sign "
            f"(f(0)={f_low:.1f} N, f(30)={f_high:.1f} N). "
            "Check speed, weight, or L/D."
        )

    AoA = AoA_low
    for _ in range(100):
        AoA = 0.5 * (AoA_low + AoA_high)
        f_mid = vertical_residual(AoA)
        if abs(f_mid) < 1.0:   # 1 N tolerance
            break
        if f_low * f_mid < 0:
            AoA_high = AoA
            f_high = f_mid
        else:
            AoA_low = AoA
            f_low = f_mid

    L, D, theta = forces(AoA)
    T_total = ( D * math.cos(gamma) + L * math.sin(gamma) ) / math.cos(theta)
    thrust_per_engine = T_total / n_engines

    return ThrustRequirement(
        thrust_per_engine=thrust_per_engine,
        angle_of_attack=math.degrees(AoA),
        angle_of_climb=climb_angle_deg,
        L_over_D=max_efficiency(mach_number),
        lift_coefficient=lift_coefficient(mach_number, math.degrees(AoA), ground_effect),
    )
