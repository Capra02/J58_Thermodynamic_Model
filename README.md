# J-58_Thermodynamic_Model

The engine model is a 0D analysis of an engine that shares similar flight conditions to the Pratt & Whitney J58.
It is part of the Aircraft Engines course held at the Università di Padova.

It is currently WIP.

The approach has the following assumptions:
- The core feature to model is the Brayton-Joule cycle, so the main focus is the core engine, meaning compressor, combustion chamber, turbine and afterburner.
- A 0D approach is being used, treating each station as a black box with input-output relationships.
- The gases are treated as ideal gases.
- The intake is simplified, modelled simply as a total pressure loss, as proper modeling of the shockwaves would require a significally more difficult approach.
- The nozzle is considered perfectly expanded even in supersonic conditions, for the same reason as before.
- The tertiary flows and bypasses to cool the engine are not considered, as it would complicate the modelling.
- Thrust request calculations are made by balancing the forces on the plane, without considering inertia forces, as calculating flight dynamics is out of scope.
- For off design calculatios the compressor and turbine map are imported from existing ones and scaled to design point.

Project aided with the use of a large language model.
