import sys
want0 = ["21001_raw-Body_mass_index_BMI", "21002_raw-Weight", "23099_raw-Body_fat_percentage", "23100_raw-Whole_body_fat_mass",
        "48_raw-Waist_circumference", "49_raw-Hip_circumference", "23127_raw-Trunk_fat_percentage", "E66-Diagnoses_main_ICD10_E66_Obesity",
        "E4_DM2-Type_2_diabetes", "2443-Diabetes_diagnosed_by_doctor", "23101_raw-Whole_body_fatfree_mass", "50_raw-Standing_height"]
want = [w.replace("-", "_") for w in want0]
h = sys.stdin.readline().rstrip("\n").split("\t")
ix = [0] + [h.index(w) for w in want if w in h]
print("\t".join(h[i] for i in ix))
for line in sys.stdin:
    p = line.rstrip("\n").split("\t")
    print("\t".join(p[i] for i in ix))
