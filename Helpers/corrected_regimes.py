import math

P_REF = 101325 # K, standard-day reference temperature
T_REF = 288.15 # Pa, standard-day reference pressure


def reduced_pressure(total_pressure):
	"""Calculates the reduced parameters for operating condition"""
	delta = total_pressure / P_REF
	return delta

def reduced_temperature(total_temperature):
	theta = total_temperature / T_REF
	return theta


def corrected_flow(m_dot, total_temperature, total_pressure):
	"""Mass flow referred to the map reference conditions (corrected flow)"""
	delta = reduced_pressure(total_pressure)
	theta = reduced_temperature(total_temperature)
	return m_dot * math.sqrt(theta) / delta


def corrected_speed(N, total_temperature):
	theta = reduced_temperature(total_temperature)
	return N / math.sqrt(theta)
