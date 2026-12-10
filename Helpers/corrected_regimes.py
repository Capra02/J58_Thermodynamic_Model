import math

P_REF = 101325 # K, standard-day reference temperature
T_REF = 288.15 # Pa, standard-day reference pressure


def reduced_parameters(p, T):
	"""Calculates the reduced parameters for operating condition"""
	delta = p / P_REF
	theta = T / T_REF
	return delta, theta


def corrected_flow(m_dot, theta, delta):
	"""Mass flow referred to the map reference conditions (corrected flow)"""
	return m_dot * math.sqrt(theta) / (delta)


def corrected_speed(N, theta):
	return N / math.sqrt(theta)
