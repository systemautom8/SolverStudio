"""Where the strengths of the built-in materials come from, and what a design may count on: one or two plain sentences per
material, shown under its numbers in the material dialogs (both libraries: materials.py here and solverstudio/core).

(2026-12-25: every entry said "Curated nominal handbook values." Half of the list are guaranteed minimum strengths, the
other half usual ones that a delivered bar may miss by 10 to 40 %, and nothing told the two apart.)

The numbers were read in the documents named; their addresses, and the check of every value of the library against them,
are in tests/bench_impact_materials.py, part `library`.
"""

NOTES = {
    "AISI 1018 Steel, cold drawn":
        "Usual values of a 25 mm cold drawn bar (SAE J1397, quoted by the PMPA in 2011). Not guaranteed.",
    "AISI 1020 Steel, hot rolled":
        "The low end for hot rolled bar: suppliers give at least 205 to 230 MPa yield and 380 to 410 MPa tensile strength.",
    "AISI 4140 Steel, Q&T":
        "Yield strength: about what a bar up to 250 mm thick is guaranteed to have (665 MPa). Tensile strength: middle of the "
        "range for up to 100 mm (930 to 1080 MPa); a thicker bar can have 850 MPa (voestalpine data sheet).",
    "AISI 304 Stainless, annealed":
        "About the guaranteed minimum (205 and 515 MPa). Plate usually has more: 290 and 600 MPa (Sandmeyer Steel).",
    "AISI 304L Stainless, annealed":
        "Guaranteed minimum (170 and 485 MPa). Plate usually has more.",
    "AISI 316 Stainless, annealed":
        "Guaranteed minimum (205 and 515 MPa). Plate usually has more: 303 and 586 MPa (Sandmeyer Steel).",
    "17-4PH Stainless, H900":
        "Guaranteed minimum of sheet and strip (1172 and 1310 MPa); usual are 1275 and 1379 MPa (Cleveland-Cliffs).",
    "Aluminum 6061-T6":
        "Usual values, not guaranteed ones. Bars and profiles must only reach 240 MPa yield and 260 MPa tensile strength "
        "(EN 755-2): enter those when the part must hold.",
    "Aluminum 7075-T6":
        "Usual values, not guaranteed ones. Sheet may have only 434 MPa yield and 510 MPa tensile strength, thick plate "
        "372 and 462 MPa (Proto Labs data sheet): enter those when the part must hold.",
    "Aluminum 5052-H32":
        "Usual values, not guaranteed ones. Sheet must only reach 130 MPa yield and 210 MPa tensile strength (EN 485-2): "
        "enter those when the part must hold.",
    "Aluminum 3004-H19 (can body)":
        "Can body sheet: yield 276 to 310 MPa, tensile strength at least 290 MPa (US patent 4,517,034).",
    "Titanium Ti-6Al-4V, annealed":
        "Usual values. Guaranteed are 828 MPa yield and 895 MPa tensile strength (AZoM).",
    "Titanium Grade 2":
        "Guaranteed minimum; usual are 345 MPa yield and 480 MPa tensile strength (Rolled Alloys).",
    "Copper C11000, annealed":
        "Usual values of soft sheet (Copper Development Association).",
    "Brass C36000":
        "Usual values of a 25 mm half-hard bar (Copper Development Association).",
    "Magnesium AZ31B":
        "Usual values when it is pulled (AZoM). Squeezed, it yields at about 97 MPa: enter that for a part under pressure.",
    "ABS":
        "Usual values of a general-purpose grade in a slow test (INEOS Terluran GP-22: 45 MPa).",
    "Polycarbonate (PC)":
        "Usual values in a slow test (Covestro Makrolon 2405: 65 MPa).",
    "Nylon 6/6":
        "Dry material in a slow test (DuPont Zytel 101L: 82 MPa). In ordinary room air it takes up water: then 55 MPa and "
        "half the stiffness.",
    "Acetal (POM)":
        "Usual values in a slow test: copolymer 61 to 66 MPa, homopolymer 72 to 76 MPa (Proto Labs data sheets).",
    "PETG":
        "Usual values in a slow test (Eastman Eastar 6763: 50 MPa).",
    "PLA (3D print, 100 % infill)":
        "Printed lying flat, slow test (Ultimaker PLA: 52.5 MPa). Pulled across the layers a print breaks at about 33 MPa.",
}
