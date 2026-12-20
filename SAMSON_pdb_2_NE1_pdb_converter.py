
# ============================================================
# SAMSON PDB -> NE1 PDB converter
#
# Handles SAMSON records such as:
#
#   HETATM    1  C   lay     1       1.358   1.358   2.875
#
# and malformed records such as:
#
#   HETATM12968 Si   lay     1      78.750 -97.758  -2.716
#
# Also repairs accidentally joined numeric fields such as:
#
#   -107.262-104.547
#
# CONECT records are preserved and validated after atom conversion.
#
# ============================================================


INPUT_FILE = "Gears in bearing beam.pdb"
OUTPUT_FILE = "Gears_lock_axle.pdb"


# ------------------------------------------------------------
# Counters
# ------------------------------------------------------------

converted = 0
skipped = 0

conect_read = 0
conect_written = 0
conect_invalid = 0
conect_missing_references = 0
conect_entries_written = 0
atom_serials = set()
pending_conect = []

record_repairs = 0
joined_number_repairs = 0

warning_count = 0

# Only print details for the first few repairs/warnings.
MAX_REPAIR_MESSAGES = 10
MAX_WARNING_MESSAGES = 10


# ------------------------------------------------------------
# Normalize the beginning of an ATOM/HETATM record.
#
# SAMSON may sometimes produce:
#
#     HETATM12968 Si ...
#
# instead of:
#
#     HETATM 12968 Si ...
#
# ------------------------------------------------------------

def normalize_record_start(line):

    stripped = line.lstrip()

    if stripped.startswith("HETATM"):

        remainder = stripped[6:]

        # If the character immediately following HETATM
        # is a digit, the serial number has been concatenated
        # with HETATM.

        if remainder and remainder[0].isdigit():

            return "HETATM " + remainder, True


    if stripped.startswith("ATOM"):

        remainder = stripped[4:]

        if remainder and remainder[0].isdigit():

            return "ATOM " + remainder, True


    return line, False


# ------------------------------------------------------------
# Repair a field containing two joined numbers.
#
# Example:
#
#     -107.262-104.547
#
# becomes:
#
#     -107.262
#     -104.547
# ------------------------------------------------------------

def repair_number_field(field):

    # Already a valid number?
    try:

        float(field)

        return [field], False

    except ValueError:
        pass


    # Look for a + or - after the first character.

    for i in range(1, len(field)):

        if field[i] not in "+-":
            continue

        first = field[:i]
        second = field[i:]


        try:

            float(first)
            float(second)

            return [first, second], True

        except ValueError:
            pass


    return [field], False


# ------------------------------------------------------------
# Repair all fields in a record.
# ------------------------------------------------------------

def repair_fields(fields):

    repaired = []
    changed = False

    for field in fields:

        new_fields, was_repaired = repair_number_field(field)

        repaired.extend(new_fields)

        if was_repaired:
            changed = True

    return repaired, changed


# ------------------------------------------------------------
# Parse standard fixed-width CONECT records, with a fallback
# for whitespace-separated SAMSON records.
# ------------------------------------------------------------

def parse_conect(line):
    payload = line.lstrip()[6:].rstrip()
    chunks = [payload[i:i + 5] for i in range(0, len(payload), 5)]
    if len(payload) % 5 == 0 and all(c.strip().isdigit() for c in chunks):
        values = [int(c) for c in chunks]
    else:
        values = []
        for token in payload.split():
            if not token.isdigit():
                raise ValueError("invalid CONECT serial")
            if len(token) <= 5:
                values.append(int(token))
            elif len(token) % 5 == 0:
                values.extend(int(token[i:i + 5]) for i in range(0, len(token), 5))
            else:
                raise ValueError("ambiguous concatenated CONECT serials")
    if len(values) < 2 or any(not 1 <= v <= 99999 for v in values):
        raise ValueError("CONECT requires valid source and target serials")
    return values


# ============================================================
# Main conversion
# ============================================================

with open(INPUT_FILE, "r") as fin, \
     open(OUTPUT_FILE, "w") as fout:

    for line_number, line in enumerate(fin, start=1):

        # ----------------------------------------------------
        # Blank lines
        # ----------------------------------------------------

        if not line.strip():
            continue


        # ----------------------------------------------------
        # CONECT
        #
        # Defer until all output atom serials are known.
        # ----------------------------------------------------

        if line.lstrip().startswith("CONECT"):

            conect_read += 1
            pending_conect.append((line_number, line))
            continue


        # ----------------------------------------------------
        # Only process ATOM / HETATM records.
        # ----------------------------------------------------

        stripped = line.lstrip()

        if not stripped.startswith(("ATOM", "HETATM")):
            continue


        # ----------------------------------------------------
        # Fix HETATM12968 -> HETATM 12968
        # ----------------------------------------------------

        normalized_line, start_was_repaired = \
            normalize_record_start(line)


        if start_was_repaired:

            record_repairs += 1

            if record_repairs <= MAX_REPAIR_MESSAGES:

                print()
                print(
                    f"REPAIRED record start "
                    f"(line {line_number}):"
                )

                print(
                    "  Before:",
                    line.rstrip()
                )

                print(
                    "  After: ",
                    normalized_line.rstrip()
                )


        # ----------------------------------------------------
        # Split into fields.
        # ----------------------------------------------------

        original_fields = normalized_line.split()


        # ----------------------------------------------------
        # Repair joined numerical fields.
        # ----------------------------------------------------

        fields, numbers_were_repaired = \
            repair_fields(original_fields)


        if numbers_were_repaired:

            joined_number_repairs += 1

            if joined_number_repairs <= MAX_REPAIR_MESSAGES:

                print()
                print(
                    f"REPAIRED joined number "
                    f"(line {line_number}):"
                )

                print(
                    "  Input:",
                    line.rstrip()
                )

                print(
                    "  Fields:",
                    fields
                )


        # ----------------------------------------------------
        # Expected format after normalization:
        #
        # 0  HETATM
        # 1  serial
        # 2  element
        # 3  residue
        # 4  residue number
        # 5  X
        # 6  Y
        # 7  Z
        # 8  occupancy
        # 9  element
        # ----------------------------------------------------

        if len(fields) < 8:

            skipped += 1
            warning_count += 1

            if warning_count <= MAX_WARNING_MESSAGES:

                print()
                print(
                    f"WARNING line {line_number}: "
                    f"not enough fields"
                )

                print(
                    "  Input:",
                    line.rstrip()
                )

                print(
                    "  Fields:",
                    fields
                )

            continue


        # ----------------------------------------------------
        # Parse the known fields directly.
        # ----------------------------------------------------

        try:

            serial = int(fields[1])

            if not 1 <= serial <= 99999:
                raise ValueError("atom serial outside standard PDB range")
            if serial in atom_serials:
                raise ValueError("duplicate atom serial")

            element = fields[2]

            x = float(fields[5])
            y = float(fields[6])
            z = float(fields[7])


        except (ValueError, IndexError) as error:

            skipped += 1
            warning_count += 1

            if warning_count <= MAX_WARNING_MESSAGES:

                print()
                print(
                    f"WARNING line {line_number}: "
                    f"could not parse atom"
                )

                print(
                    "  Error:",
                    error
                )

                print(
                    "  Input:",
                    line.rstrip()
                )

                print(
                    "  Fields:",
                    fields
                )

            continue


        # ====================================================
        # Write NE1-compatible HETATM record
        # ====================================================

        pdb_line = (
            f"HETATM"
            f"{serial:5d}"
            f" "
            f"{element:^4}"
            f" "
            f"{'':3}"
            f" "
            f"A"
            f"{1:4d}"
            f"    "
            f"{x:8.3f}"
            f"{y:8.3f}"
            f"{z:8.3f}"
            f"{1.00:6.2f}"
            f"{0.00:6.2f}"
            f"          "
            f"{element:>2}"
            f"\n"
        )


        fout.write(pdb_line)

        converted += 1
        atom_serials.add(serial)

    # Preserve input direction, order and repeated targets (which may
    # encode bond order). Do not infer or add reciprocal bonds.
    for line_number, line in pending_conect:
        try:
            source, *targets = parse_conect(line)
        except ValueError as error:
            conect_invalid += 1
            warning_count += 1
            if warning_count <= MAX_WARNING_MESSAGES:
                print(f"WARNING line {line_number}: {error}: {line.rstrip()}")
            continue

        missing = [target for target in targets if target not in atom_serials]
        if source not in atom_serials or missing:
            conect_missing_references += len(missing) + int(source not in atom_serials)
            warning_count += 1
            if warning_count <= MAX_WARNING_MESSAGES:
                print(f"WARNING line {line_number}: missing atom references "
                      f"{([source] if source not in atom_serials else []) + missing}")
        if source not in atom_serials:
            continue
        targets = [target for target in targets if target in atom_serials]
        # Standard PDB permits four target serials per CONECT record.
        for i in range(0, len(targets), 4):
            group = targets[i:i + 4]
            fout.write(f"CONECT{source:5d}" + "".join(f"{target:5d}" for target in group) + "\n")
            conect_written += 1
            conect_entries_written += len(group)



# ============================================================
# Summary
# ============================================================

print()
print("=" * 65)
print("SAMSON -> NE1 PDB conversion complete")
print("=" * 65)

print(
    f"Atoms converted:          {converted}"
)

print(
    f"Atoms skipped:            {skipped}"
)

print(
    f"CONECT records read:      {conect_read}"
)
print(f"CONECT records written:   {conect_written}")
print(f"CONECT target entries:    {conect_entries_written}")
print(f"Invalid CONECT records:   {conect_invalid}")
print(
    f"Missing atom references:  {conect_missing_references}"
)

print(
    f"Record-start repairs:     {record_repairs}"
)

print(
    f"Joined-number repairs:    {joined_number_repairs}"
)

print("=" * 65)
print()

if warning_count > MAX_WARNING_MESSAGES:

    print(
        f"Additional warnings not shown: "
        f"{warning_count - MAX_WARNING_MESSAGES}"
    )

print()

