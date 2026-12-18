# 2 kW Bidirectional Dual Active Bridge (DAB) Converter

## Project Overview
This project focuses on the design and simulation of a **2 kW bidirectional Dual Active Bridge (DAB) DC-DC converter** using MATLAB/Simulink. It implements SPS, EPS and DPS modulation techniques to improve power transfer, reduce circulating power and enhance soft-switching performance.

## Specifications

| Parameter | Value |
|---|---|
| Rated Power | 2 kW |
| Input Voltage | 200 V (170–230 V) |
| Output Voltage | 400 V |
| Switching Frequency | 50 kHz |
| Transformer Ratio | 1:2 |
| Converter Type | Bidirectional DC-DC |

## Key Features
- SPS modulation with dual-loop PI control and feed-forward.
- EPS and DPS modulation for reduced circulating power.
- Particle Swarm Optimization (PSO) for phase-shift optimization.
- Zero Voltage Switching (ZVS) analysis.
- Inductor current, THD and efficiency analysis.
- Bidirectional power flow operation.

## Simulation Results
- Maintained output voltage within **±2%** during load variations.
- Reduced backflow power by **43–76% with EPS** and **80–95% with DPS** at rated power.
- Reduced inductor current THD from **29.3% to 21.0%** at 170 V using EPS.
- Estimated rated-power efficiency of **97.6–98.1%** using a separate loss model.

## Tools & Technologies
- MATLAB
- Simulink
- Power Electronics
- PI Controller
- Particle Swarm Optimization (PSO)

## Applications
- Electric Vehicle (EV) charging
- Battery Energy Storage Systems
- DC Microgrids
- Bidirectional power conversion

## Project Objective
To develop an efficient bidirectional isolated DC-DC converter and compare SPS, EPS and DPS modulation techniques for improved power transfer and reduced current stress.

## Author
Krishna Chaudhary — Electrical Engineering, Motilal Nehru National Institute of Technology Allahabad
