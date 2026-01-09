#!/bin/bash
#---------------------------------------
# Generate the qtst analysis input file.
#---------------------------------------
cat > qtst_input.yaml <<!
barrier_data:
  - id: 1
    name: "right_barrier"
    stable_frequency_file: "stable_1.yaml"
    saddle_frequency_file: "saddle.yaml"
    adiabatic_barrier_height: 0.8            # eV
    barrier_imaginary_frequency: 33.140575   # THz
    integral_down_limit: -100
    temperatures: [200, 250, 300, 400, 500, 600, 800, 1000, 1400, 1800, 2200]
  - id: 2
    name: "left_barrier"
    stable_frequency_file: "stable_2.yaml"
    saddle_frequency_file: "saddle.yaml"
    adiabatic_barrier_height: 0.8        # eV
    barrier_imaginary_frequency: 46.41   # THz
    integral_down_limit: -100
    temperatures: [200, 250, 300, 400, 500, 600, 800, 1000, 1400, 1800, 2200]
!