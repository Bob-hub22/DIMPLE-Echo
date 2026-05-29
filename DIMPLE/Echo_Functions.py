import streamlit as st
import ast
import os
import sys
import re
import tempfile
import pathlib
from io import StringIO
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import textwrap
import io
import zipfile
import logging
import traceback
import textwrap
import openpyxl
import logging
import traceback
pd.set_option('display.max_rows', None)  # None means unlimited rows

PLATE_SPECS = {
    '384PP': {
        'dead_volume_uL': 25,
        'max_volume_uL': 55,
        'liquid_class': '384PP_AQ_BP'
    },
    '384LDVPlus': {
        'dead_volume_uL': 6,
        'max_volume_uL': 13,
        'liquid_class': '384LDV_Plus_AQ_GP'
    }
}
ROWS96 = 'ABCDEFGH'
COLS96 = range(1, 13)
# Preferentially assign by column: A1, B1, ..., H1, A2, B2...
WELLS96 = [r + str(c) for c in COLS96 for r in ROWS96]
def run_validation_tests():
    """Run basic validation tests on the code"""
    test_results = []

    # Test 1: Well format validation
    try:
        assert validate_well_format("A1", "96w") == True
        assert validate_well_format("H12", "96w") == True
        assert validate_well_format("I1", "96w") == False
        assert validate_well_format("A13", "96w") == False
        assert validate_well_format("P24", "384w") == True
        assert validate_well_format("Q1", "384w") == False
        test_results.append(("Well format validation", "PASS", ""))
    except Exception as e:
        test_results.append(("Well format validation", "FAIL", str(e)))

    # Test 2: Plate type detection
    try:
        assert detect_plate_type_from_wells(["A1", "B2", "H12"]) == "96w"
        assert detect_plate_type_from_wells(["A1", "P24", "H12"]) == "384w"
        test_results.append(("Plate type detection", "PASS", ""))
    except Exception as e:
        test_results.append(("Plate type detection", "FAIL", str(e)))

    # Test 3: Quadrant mapping
    try:
        qmap = map_96_to_384_quadrant(1)
        assert len(qmap) == 96
        assert qmap["A1"] == "A1"  # Q1 should be odd columns, A rows
        test_results.append(("Quadrant mapping", "PASS", ""))
    except Exception as e:
        test_results.append(("Quadrant mapping", "FAIL", str(e)))

    return test_results


# Plot a 96-well plate map of source volumes
def plot_96_well_plate(volumes, molecule_names=None, max_width=12, title=None):
    rows = 'ABCDEFGH'
    cols = [str(i) for i in range(1, 13)]
    plate_map = np.zeros((8, 12), dtype=float)
    for well, vol in volumes.items():
        if well and well[0] in rows:
            try:
                r = rows.index(well[0])
                c = int(well[1:]) - 1
                plate_map[r, c] = vol
            except:
                continue
    fig, ax = plt.subplots(figsize=(12, 6))
    # powder blue background
    ax.set_facecolor('#B0E0E6')
    cax = ax.matshow(plate_map, cmap="viridis", alpha=0.8)
    fig.colorbar(cax, label="Volume (nL)", fraction=0.046, pad=0.04)
    for i in range(8):
        for j in range(12):
            well_label = rows[i] + cols[j]
            vol = plate_map[i, j]
            text_lines = []
            if vol > 0:
                text_lines.append(f"{int(vol)} nL")
                if molecule_names and well_label in molecule_names:
                    wrapped = textwrap.fill(molecule_names[well_label], width=max_width)
                    text_lines.append(wrapped)
            text = "\n".join(text_lines)
            # Always use black font for readability, smaller size
            ax.text(j, i, text, va='center', ha='center', fontsize=6, color='black')
    ax.set_xticks(range(12))
    ax.set_xticklabels(cols, fontsize=10)
    ax.set_yticks(range(8))
    ax.set_yticklabels(list(rows), fontsize=10)
    # ensure A row is at the top (default origin is upper)
    # no axis inversion
    ax.tick_params(top=True, bottom=False, left=True, right=False,
                   labeltop=True, labelbottom=False)
    # set dynamic title
    if title:
        ax.set_title(title, fontsize=14)
    else:
        ax.set_title("96-Well Plate Source Layout", fontsize=14)
    plt.tight_layout()
    return fig


# Plot destination 96-well plate map of fragment names
def plot_96_destination_plate(mapping, max_width=12, title=None):
    rows = 'ABCDEFGH'
    cols = [str(i) for i in range(1, 13)]
    plate_map = np.zeros((8, 12), dtype=float)
    fig, ax = plt.subplots(figsize=(12, 6))
    # light background
    ax.set_facecolor('#F0F8FF')
    # Loop wells to place text
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            well = r + c
            text = mapping.get(well, '')
            if text:
                wrapped = textwrap.fill(str(text), width=max_width)
                # use smaller font
                ax.text(j, i, wrapped, va='center', ha='center', fontsize=6, color='black')
    # Major ticks at cell centers
    ax.set_xticks(range(12))
    ax.set_yticks(range(8))
    ax.set_xticklabels(cols, fontsize=10)
    ax.set_yticklabels(list(rows), fontsize=10)
    # Minor ticks for grid lines at cell borders
    ax.set_xticks(np.arange(-0.5, 12, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, 8, 1), minor=True)
    ax.grid(which="minor", color="gray", linestyle='-', linewidth=0.5)
    # ensure A row is at the top
    ax.invert_yaxis()
    ax.tick_params(top=True, bottom=False, left=True, right=False,
                   labeltop=True, labelbottom=False)
    # Title
    if title:
        ax.set_title(title, fontsize=14)
    plt.tight_layout()
    return fig


# Plot a 384-well plate map of source volumes and molecules
def plot_384_well_plate(volumes, molecule_names=None, max_width=12, title=None):
    rows = 'ABCDEFGHIJKLMNOP'
    cols = [str(i) for i in range(1, 25)]
    plate_map = np.zeros((16, 24), dtype=float)
    for well, vol in volumes.items():
        if well and well[0] in rows:
            try:
                ri = rows.index(well[0])
                ci = int(well[1:]) - 1
                plate_map[ri, ci] = vol
            except:
                continue
    fig, ax = plt.subplots(figsize=(12, 8))
    ax.set_facecolor('#B0E0E6')
    cax = ax.matshow(plate_map, cmap='viridis', alpha=0.8)
    fig.colorbar(cax, label='Volume (nL)', fraction=0.03, pad=0.04)
    for i in range(16):
        for j in range(24):
            well_label = rows[i] + str(j + 1)
            vol = plate_map[i, j]
            text_lines = []
            if vol > 0:
                text_lines.append(f"{int(vol)} nL")
                if molecule_names and well_label in molecule_names:
                    wrapped = textwrap.fill(molecule_names[well_label], width=max_width)
                    text_lines.append(wrapped)
            text = "\n".join(text_lines)
            # smaller text for readability
            ax.text(j, i, text, va='center', ha='center', fontsize=6, color='black')
    ax.set_xticks(range(24))
    ax.set_yticks(range(16))
    ax.set_xticklabels(cols, fontsize=8)
    ax.set_yticklabels(list(rows), fontsize=8)
    # ensure A row is at the top; matshow origin is 'upper' by default
    # no inversion required
    ax.tick_params(top=True, bottom=False, left=True, right=False,
                   labeltop=True, labelbottom=False)
    if title:
        ax.set_title(title, fontsize=14)
    plt.tight_layout()
    return fig


# Helper: map 96-well source to 384-well quadrant wells
def map_96_to_384_quadrant(quadrant):
    rows = 'ABCDEFGHIJKLMNOP'
    cols = list(range(1, 25))
    odd = cols[::2]
    even = cols[1::2]
    a_rows = rows[::2]
    b_rows = rows[1::2]
    if quadrant == 1:
        wells384 = [r + str(c) for r in a_rows for c in odd]
    elif quadrant == 2:
        wells384 = [r + str(c) for r in a_rows for c in even]
    elif quadrant == 3:
        wells384 = [r + str(c) for r in b_rows for c in odd]
    elif quadrant == 4:
        wells384 = [r + str(c) for r in b_rows for c in even]
    else:
        raise ValueError("quadrant must be 1-4")
    sp96 = [r + str(c) for r in 'ABCDEFGH' for c in range(1, 13)]
    return dict(zip(sp96, wells384))


# 96-well labels
ROWS96 = 'ABCDEFGH'
COLS96 = range(1, 13)
# Preferentially assign by column: A1, B1, ..., H1, A2, B2...
WELLS96 = [r + str(c) for c in COLS96 for r in ROWS96]


def validate_well_format(well, plate_type='384w'):
    """
    Validate that a well name is valid for the given plate type.
    Returns True if valid, False otherwise.
    """
    if not isinstance(well, str):
        return False
    if plate_type == '384w':
        valid_rows = 'ABCDEFGHIJKLMNOP'
        max_col = 24
    elif plate_type == '96w':
        valid_rows = 'ABCDEFGH'
        max_col = 12
    else:
        return False

    if not well or len(well) < 2:
        return False
    row = well[0]
    try:
        col = int(well[1:])
    except ValueError:
        return False

    return row in valid_rows and 1 <= col <= max_col


def detect_plate_type_from_wells(wells):
    """
    Detect if wells are from a 96w or 384w plate.
    Returns '96w', '384w', or None if cannot determine.
    """
    has_96w = False
    has_384w = False

    for well in wells:
        if not isinstance(well, str):
            continue
        if validate_well_format(well, '96w'):
            has_96w = True
        if validate_well_format(well, '384w') and not validate_well_format(well, '96w'):
            has_384w = True

    # If has wells outside 96w range, it's 384w
    if has_384w:
        return '384w'
    elif has_96w:
        return '96w'
    return None


def validate_plate_wells(df_plate, plate_id_col='Plate_ID', well_col='Well', plate_type_col='Plate_Type'):
    """
    Validate wells in a plate DataFrame.
    Returns (is_valid, error_message, plate_info_dict)
    plate_info_dict: {plate_id: {'type': '96w'/'384w', 'wells': set(), 'plate_type': '384PP'/'384LDVPlus'}}
    """
    if well_col not in df_plate.columns:
        return False, f"Column '{well_col}' not found", {}

    if plate_id_col not in df_plate.columns:
        return False, f"Column '{plate_id_col}' not found", {}

    # Check if Plate_Type column exists (required for primer plates)
    has_plate_type = plate_type_col in df_plate.columns

    plate_info = {}

    for plate_id in df_plate[plate_id_col].unique():
        df_p = df_plate[df_plate[plate_id_col] == plate_id]
        wells = df_p[well_col].tolist()

        # Check for duplicates
        well_counts = df_p[well_col].value_counts()
        duplicates = well_counts[well_counts > 1]
        if not duplicates.empty:
            dup_wells = ', '.join(duplicates.index.tolist())
            return False, f"Plate '{plate_id}' has duplicate wells: {dup_wells}", {}

        # Detect plate type (96w vs 384w)
        plate_type = detect_plate_type_from_wells(wells)
        if plate_type is None:
            return False, f"Plate '{plate_id}': Cannot determine plate type from wells", {}

        # Validate all wells for detected plate type
        invalid_wells = []
        for well in wells:
            if not validate_well_format(well, plate_type):
                invalid_wells.append(well)

        if invalid_wells:
            inv_str = ', '.join(invalid_wells)
            return False, f"Plate '{plate_id}' ({plate_type}): Invalid wells: {inv_str}", {}

        # Validate Plate_Type consistency if column exists
        source_plate_type = None
        if has_plate_type:
            plate_types = df_p[plate_type_col].unique()
            if len(plate_types) > 1:
                return False, f"Plate '{plate_id}' has inconsistent Plate_Type values: {', '.join(map(str, plate_types))}", {}
            source_plate_type = plate_types[0]
            # Validate it's a known type
            if source_plate_type not in PLATE_SPECS:
                return False, f"Plate '{plate_id}' has unknown Plate_Type '{source_plate_type}'. Valid types: {', '.join(PLATE_SPECS.keys())}", {}

        plate_info[plate_id] = {
            'type': plate_type,
            'wells': set(wells),
            'plate_type': source_plate_type  # Will be None if no Plate_Type column
        }

    return True, "", plate_info


def calculate_source_wells(df, dead_volume_uL=25, max_volume_uL=55):
    """
    Given a DataFrame with columns ['Molecule', 'Transfer Volume'],
    group transfers by molecule and pack into source wells based on dead and max volumes.
    Returns a DataFrame with columns ['Well_id','Molecule','Minimum Volume (nL)','Transfer_IDs'].
    """
    # Preserve df.index as transfer IDs and sort molecules alphabetically
    groups = df.groupby('Molecule').groups
    molecules = sorted(groups.keys(), key=lambda x: str(x))
    SourcePlate96 = {}
    well_id = 0
    for mol in molecules:
        tids = groups[mol]
        fill_vol = dead_volume_uL * 1000
        max_vol = max_volume_uL * 1000
        transfer_list = []
        for idx, tid in enumerate(tids):
            tvol = df.at[tid, 'Transfer Volume']
            # If adding fits and not final transfer, accumulate
            if fill_vol + tvol <= max_vol and idx < len(tids) - 1:
                transfer_list.append(tid)
                fill_vol += tvol
            else:
                transfer_list.append(tid)
                fill_vol += tvol
                SourcePlate96[well_id] = [mol, fill_vol, transfer_list.copy()]
                well_id += 1
                # reset for next well
                fill_vol = dead_volume_uL * 1000
                transfer_list = []
    # build result DataFrame
    rows = []
    for wid, (mol, minvol, tids) in SourcePlate96.items():
        rows.append({
            'Well_id': wid,
            'Molecule': mol,
            'Minimum Volume (nL)': minvol,
            'Transfer_IDs': tids
        })
    return pd.DataFrame(rows)


class SourcePlate:
    def __init__(self, plate_type):
        self.plate_type = plate_type
        if plate_type == '384PP':
            self.dead_volume_uL = 25
            self.max_volume_uL = 55
            self.liquid_calibration = '384PP_AQ_BP'
        elif plate_type == '384LDVPlus':
            self.dead_volume_uL = 6
            self.max_volume_uL = 13
            self.liquid_calibration = '384LDV_Plus_AQ_GP'  # This calibration is appropriate for master mixes.  Can still use 384PP plates with this calibration.
        else:
            raise ValueError(f"Unknown plate type: {plate_type}")


class AssemblyProcessor:
    def __init__(self, plate_type, source_plate_name, assm_vol_uL, fmol, insert_vector_ratio,
                 destination_plate_type, use_quadrants, echo_mm_transfer,
                 add_atp, atp_mM, vector_in_mm, parts_in_mm,
                 calculate_lowest_mm, mm_percent_extra, set_destination_quadrant, mm_fold_conc=None,
                 dedicated_mm_source=False, mm_starting_well=None):
        self.plate = SourcePlate(plate_type=plate_type)
        self.source_plate_name = source_plate_name
        self.assm_vol_uL = assm_vol_uL
        self.fmol = fmol
        self.insert_vector_ratio = insert_vector_ratio
        self.destination_plate_type = destination_plate_type
        self.use_quadrants = use_quadrants
        self.echo_mm_transfer = echo_mm_transfer
        self.add_atp = add_atp
        self.atp_mM = atp_mM
        self.vector_in_mm = vector_in_mm
        self.parts_in_mm = parts_in_mm
        self.calculate_lowest_mm = calculate_lowest_mm
        self.mm_percent_extra = mm_percent_extra
        self.mm_fold_conc = mm_fold_conc
        self.wells96 = wells96
        self.set_destination_quadrant = set_destination_quadrant
        self.dedicated_mm_source = dedicated_mm_source
        self.mm_starting_well = mm_starting_well
        # We'll store which plate type the user selected for PARTS
        self.parts_plate_type = plate_type  # user-chosen
        # We'll define a forced plate type for MMW if dedicated
        self.mmw_plate_type = '384PP'

    def validate_well_format(self, well):
        """Validate that well is in correct 384-well format (e.g., A1, B12, P24)"""
        if not well:
            return False
        import re
        pattern = r'^[A-P]([1-9]|1[0-9]|2[0-4])$'  # A-P rows, 1-24 columns
        return bool(re.match(pattern, well))

    def determine_well_quadrant(self, well):
        """Determine which quadrant a 384-well belongs to"""
        if not self.validate_well_format(well):
            raise ValueError(f"Invalid well format: {well}")

        row_letter = well[0]
        col_number = int(well[1:])

        # Determine if row is in top half (A,C,E,G,I,K,M,O) or bottom half (B,D,F,H,J,L,N,P)
        top_rows = 'ACEGIKMO'
        is_top_half = row_letter in top_rows

        # Determine if column is odd (1,3,5...) or even (2,4,6...)
        is_odd_col = (col_number % 2 == 1)

        # Quadrant logic:
        # Q1: Top half, odd columns (A,C,E... × 1,3,5...)
        # Q2: Top half, even columns (A,C,E... × 2,4,6...)
        # Q3: Bottom half, odd columns (B,D,F... × 1,3,5...)
        # Q4: Bottom half, even columns (B,D,F... × 2,4,6...)

        if is_top_half and is_odd_col:
            return 1
        elif is_top_half and not is_odd_col:
            return 2
        elif not is_top_half and is_odd_col:
            return 3
        else:  # bottom half, even columns
            return 4

    def create_custom_mm_mapping(self, source96_df, starting_well, df_LUT):
        """Create custom mapping for mastermix/water starting from a specific well"""
        # Get all occupied wells to avoid conflicts
        occupied_wells = set(df_LUT.dropna(subset=['Source Well 384'])['Source Well 384'].tolist())

        # Generate list of wells in the same quadrant, starting from the specified well
        quadrant = self.determine_well_quadrant(starting_well)
        _, _, full384q = self.map_96_to_384(quadrant)

        # Find the index of starting well in the quadrant list
        try:
            start_index = full384q.index(starting_well)
        except ValueError:
            raise ValueError(f"Starting well {starting_well} not found in quadrant {quadrant}")

        # Create list starting from the specified well
        available_wells = full384q[start_index:]  # Start from specified well

        # Filter out occupied wells
        available_wells = [well for well in available_wells if well not in occupied_wells]

        # Check if we have enough wells
        needed_wells = len(source96_df)
        if len(available_wells) < needed_wells:
            raise ValueError(
                f"Not enough available wells starting from {starting_well}. Need {needed_wells} wells but only {len(available_wells)} available.")

        # Assign wells to each source96 entry
        result_wells = []
        for i, (idx, row) in enumerate(source96_df.iterrows()):
            if i < len(available_wells):
                result_wells.append(available_wells[i])
            else:
                raise ValueError(f"Ran out of available wells for mastermix assignment")

        logging.info(f"Custom mastermix mapping: assigned {len(result_wells)} wells starting from {starting_well}")
        return result_wells

    def create_custom_mm_mapping_optimized(self, source96_df, starting_well, df_LUT):
        """Create custom mapping that preserves optimized well structure but starts from specified position"""
        # Get all occupied wells to avoid conflicts
        occupied_wells = set(df_LUT.dropna(subset=['Source Well 384'])['Source Well 384'].tolist())

        # Generate list of wells in the same quadrant, starting from the specified well
        quadrant = self.determine_well_quadrant(starting_well)
        _, _, full384q = self.map_96_to_384(quadrant)

        # Find the index of starting well in the quadrant list
        try:
            start_index = full384q.index(starting_well)
        except ValueError:
            raise ValueError(f"Starting well {starting_well} not found in quadrant {quadrant}")

        # Create list starting from the specified well
        available_wells = full384q[start_index:]  # Start from specified well

        # Filter out occupied wells
        available_wells = [well for well in available_wells if well not in occupied_wells]

        # Get unique source wells (the optimized ones) - don't assign per transfer
        unique_source_wells = source96_df['Source Well 96'].unique()
        needed_wells = len(unique_source_wells)

        if len(available_wells) < needed_wells:
            raise ValueError(
                f"Not enough available wells starting from {starting_well}. Need {needed_wells} wells but only {len(available_wells)} available.")

        # Map each unique source well to a 384-well position
        well_mapping = {}
        for i, source_well_96 in enumerate(unique_source_wells):
            well_mapping[source_well_96] = available_wells[i]

        # Apply mapping to all rows in source96_df
        result_wells = [well_mapping[well96] for well96 in source96_df['Source Well 96']]

        logging.info(f"Custom optimized mapping: {needed_wells} optimized wells starting from {starting_well}")
        return result_wells

    def map_96_to_384(self, quadrant):
        # Create dictionaries and lists to map wells to a 384w plate.
        rows = 'ABCDEFGHIJKLMNOP'
        cols = list(range(1, 25))
        oddCols = cols[::2]
        evenCols = cols[1::2]
        aRows = rows[::2]
        bRows = rows[1::2]

        # This section makes a list of wells for a specific quadrant only (max 96)
        if quadrant == 1:
            wells384 = [i + str(j) for i in aRows for j in oddCols]
        elif quadrant == 2:
            wells384 = [i + str(j) for i in aRows for j in evenCols]
        elif quadrant == 3:
            wells384 = [i + str(j) for i in bRows for j in oddCols]
        elif quadrant == 4:
            wells384 = [i + str(j) for i in bRows for j in evenCols]
        else:
            raise ValueError("quadrant must be 1, 2, 3, or 4")

        # This section makes lists of 384 wells that extend beyond a single quadrant.
        # Allows downstream mapping of wells.
        # Currently being used to auto assign destination wells but could be applied to source wells.

        # full384: all wells in 384 plate, column-wise
        full384 = [r + str(c) for c in range(1, 25) for r in rows]

        # full384q: wells in a quadrant-based pattern
        full384q = []
        if quadrant < 2:  # Starts mapping at the input quadrant. For example quadrant = 2 will start mapping at Q2 and continue to Q4.
            # Q1 (aRows, oddCols)
            for j in oddCols:
                for i in aRows:
                    full384q.append(i + str(j))
        if quadrant < 3:
            # Q2 (aRows, evenCols)
            for j in evenCols:
                for i in aRows:
                    full384q.append(i + str(j))
        if quadrant < 4:
            # Q3 (bRows, oddCols)
            for j in oddCols:
                for i in bRows:
                    full384q.append(i + str(j))
        # Q4 (bRows, evenCols)
        for j in evenCols:
            for i in bRows:
                full384q.append(i + str(j))

        # Generate 96W well map
        SP96 = [r + str(c) for r in 'ABCDEFGH' for c in range(1, 13)]

        Qmap = dict(zip(SP96, wells384))
        # Qmap is a dictionary of 96w plate to one specific quadrant (only does 96:96)
        # full 384 is a list of 384w plate wells in a column-wise format
        # full384q is a list of 384w plate wells by quadrant, starting from the indicated input quadrant.
        return Qmap, full384, full384q

    def get_assm(self, file):
        # Open the input file, do some data validation, auto-assign destination wells (optional), and produce output dataframes for processing.
        logging.info("Starting get_assm method")
        try:
            file.seek(0)
            df = pd.read_excel(file, sheet_name='Assembly_list')
            logging.info(f"Successfully read Assembly_list sheet with {len(df)} rows")
            logging.debug(f"Assembly_list columns: {df.columns.tolist()}")
            logging.debug(f"First few rows of Assembly_list:\n{df.head()}")

        except Exception as e:
            logging.error(f"Error reading Excel file: {e}")
            logging.error(f"Exception type: {type(e)}")
            logging.error(f"Traceback: {traceback.format_exc()}")
            st.error(f"Error reading Excel file: {e}")
            st.error(f"Exception type: {type(e)}")
            # raise

        # Check if 'Destination Well' exists
        if 'Destination Well' not in df.columns:
            raise ValueError("'Destination Well' column is missing from the Assembly_list sheet")

        # Check for duplicate Plasmid names assigned to the same Destination Well BEFORE reducing the dataframe
        logging.info("Checking for duplicate plasmid names per destination well")
        logging.debug(f"Original df columns: {df.columns.tolist()}")
        logging.debug(f"Original df shape: {df.shape}")

        # First, drop any rows with missing Plasmid name or Destination Well
        try:
            df_clean = df.dropna(subset=['Destination Well', 'Plasmid name'])
            logging.info(f"After cleaning, {len(df_clean)} rows remain from original {len(df)}")
        except Exception as e:
            logging.error(f"Error during df cleaning: {e}")
            logging.error(f"Error type: {type(e)}")
            logging.error(f"df columns: {df.columns}")
            logging.error(f"Traceback: {traceback.format_exc()}")
            raise Exception(f"Error cleaning dataframe for plasmid validation: {e}")

        if len(df_clean) > 0:
            try:
                # Check if any destination well has multiple different plasmid names
                logging.debug("Starting groupby operation for plasmid validation")
                well_plasmid_counts = df_clean.groupby('Destination Well')['Plasmid name'].nunique()
                logging.debug(f"Well plasmid counts: {well_plasmid_counts}")

                wells_with_multiple_plasmids = well_plasmid_counts[well_plasmid_counts > 1]
                logging.debug(f"Wells with multiple plasmids: {wells_with_multiple_plasmids}")

                if not wells_with_multiple_plasmids.empty:
                    # Get the details of which plasmids are assigned to each problematic well
                    problem_wells = wells_with_multiple_plasmids.index.tolist()
                    duplicate_dict = {}
                    for well in problem_wells:
                        plasmids = df_clean[df_clean['Destination Well'] == well]['Plasmid name'].unique().tolist()
                        duplicate_dict[well] = plasmids
                    logging.error(f"Multiple plasmids per well found: {duplicate_dict}")
                    raise Exception(f"Multiple plasmids assigned to the same destination well: {duplicate_dict}")
            except Exception as e:
                logging.error(f"Error during plasmid validation: {e}")
                logging.error(f"Error type: {type(e)}")
                logging.error(f"Traceback: {traceback.format_exc()}")
                raise Exception(f"Error validating plasmid assignments: {e}")

        logging.info("No duplicate plasmid assignments found")

        melt = df.melt(
            id_vars=['Assembly number', 'Plasmid name', 'Destination Well'],
            value_vars=['Part 1 (Vector)', 'Part 2'],
            value_name='Molecule Name', var_name='Part number'
        ).dropna(subset=['Molecule Name'])
        melt = melt.drop(columns=['Destination Well'])

        assm_num = df['Assembly number'].max()

        # Auto-assign destination wells if not specified
        if df['Destination Well'].isna().any():
            if self.destination_plate_type == '96w':
                for n in range(assm_num):
                    df.loc[df['Assembly number'] == n + 1, 'Destination Well'] = wells96[n]
            elif self.destination_plate_type == '384w':
                x, wells384, wells384q = self.map_96_to_384(quadrant=self.set_destination_quadrant)
                if self.use_quadrants:
                    # Assign using wells384q
                    for n in range(assm_num):
                        df.loc[df['Assembly number'] == n + 1, 'Destination Well'] = str(wells384q[n])
                else:
                    # Assign using wells384
                    # wells384 was from Q1 in the original code snippet
                    # but we have only Qmap from map. Let's just use wells384q as a stand-in.
                    for n in range(assm_num):
                        df.loc[df['Assembly number'] == n + 1, 'Destination Well'] = wells384[n]
            else:
                raise Exception('Use 96w or 384w as destination well type.')

        df = df[['Assembly number', 'Destination Well']]
        melt2 = melt.merge(df, how='inner', on=['Assembly number'])

        file.seek(0)
        df_LUT = pd.read_excel(file, sheet_name='LUT')
        logging.info(f"Successfully read LUT sheet with {len(df_LUT)} rows")
        logging.debug(f"LUT columns: {df_LUT.columns.tolist()}")
        logging.debug(f"First few rows of LUT:\n{df_LUT.head()}")

        # Identify which molecule names in melt2 are not in df_LUT
        logging.info("Checking for missing molecule names in LUT")
        missing_names = melt2.loc[~melt2['Molecule Name'].isin(df_LUT['Molecule Name']), 'Molecule Name']

        # If any missing names are found, raise an exception
        if not missing_names.empty:
            # Convert the missing names to a list or string for the error message
            missing_list = missing_names.unique().tolist()
            logging.error(f"Missing molecule names: {missing_list}")
            raise Exception(f"These molecule(s) were not found in the Lookup Table: {missing_list}")

        logging.info("All molecule names found in LUT")

        # Check for duplicate Source Well 384 assignments in LUT (excluding blanks and NaN)
        logging.info("Checking for duplicate Source Well 384 assignments")
        source_wells_assigned = df_LUT.dropna(subset=['Source Well 384'])
        source_wells_assigned = source_wells_assigned[source_wells_assigned['Molecule Name'] != 'Blank']
        logging.debug(f"Source wells assigned: {len(source_wells_assigned)} entries")

        if len(source_wells_assigned) > 0:
            duplicate_wells = source_wells_assigned['Source Well 384'].duplicated(keep=False)
            if duplicate_wells.any():
                duplicate_entries = source_wells_assigned[duplicate_wells][['Molecule Name', 'Source Well 384']]
                duplicate_wells_list = duplicate_entries.groupby('Source Well 384')['Molecule Name'].apply(
                    list).to_dict()
                logging.error(f"Duplicate source wells found: {duplicate_wells_list}")
                raise Exception(f"Duplicate Source Well 384 assignments found: {duplicate_wells_list}")

        logging.info("No duplicate source wells found")

        assm_df = melt2.merge(right=df_LUT, on='Molecule Name', how='inner').sort_values("Assembly number").reset_index(
            drop=True)
        # assm_df = assm_df.dropna(axis=1)
        assm_df = assm_df.dropna(subset=['Plasmid name'])
        return assm_df, assm_num, df_LUT

    def get_part_transfers(self, assm_df):
        # Calculates liquid transfer volumes based on input params (fmol, uL assembly, insert:vector ratio, etc)
        # assm_df, y, z = self.get_assm(file)
        assm_vol_nL = 1000 * self.assm_vol_uL
        # fmol calculation can be refined if needed, currently fmol is user input
        assm_df['Transfer volume (nL)'] = round(
            #(self.fmol / 1000 * 660 * 1e-6 * assm_df['Length'] * 1e6) /
            #assm_df['Concentration (ng/uL)']
            1000 * self.fmol / ((1e6 * assm_df['Concentration (ng/uL)']) / (660 * assm_df['Length']))
        )
        # Apply insert to vector ratio
        assm_df.loc[(assm_df['Part number'] != 'Part 1 (Vector)'), 'Transfer volume (nL)'] *= self.insert_vector_ratio
        return assm_df

    def move_parts_to_mm(self, assm_df):
        # Checks if user has elected to put any part DNA into the mastermix, and removes these from the liquid transfer list
        part_df = self.get_part_transfers(assm_df)
        # If vector_in_mm is True, add the vector to parts_in_mm if not already there
        if self.vector_in_mm:
            vector_list = part_df.loc[part_df['Part number'] == "Part 1 (Vector)", 'Molecule Name'].unique()
            if len(vector_list) > 1:
                raise Exception("Cannot include multiple vectors in the master mix.")
            if len(vector_list) == 1:
                vector = vector_list[0]
                if vector not in self.parts_in_mm:
                    self.parts_in_mm.append(vector)

        # Remove parts assigned to master mix from direct transfers
        filtered_df = part_df[~part_df['Molecule Name'].isin(self.parts_in_mm)]
        return filtered_df, self.parts_in_mm

    def check_part_vols(self, assm_df):
        # Make sure the part concentrations are acceptable with the desired input params (fold-concentration of mastermix, fmol, etc)
        assm_vol_nL = 1000 * self.assm_vol_uL
        part_transfers, y = self.move_parts_to_mm(assm_df)
        summed = part_transfers.groupby(by=['Assembly number', 'Destination Well', 'Plasmid name']).sum().reset_index()

        # Determine max_mm_vol_nL
        max_total_transfer_vol = summed['Transfer volume (nL)'].max()
        if self.calculate_lowest_mm:
            max_mm_vol_nL = assm_vol_nL - max_total_transfer_vol
        else:
            # If user provides a fold conc.
            max_mm_vol_nL = assm_vol_nL / self.mm_fold_conc

        # Determine max concentration constraints
        if self.echo_mm_transfer:
            max_concentration = 2  # from original logic
        else:
            max_concentration = 10

        vol_for_X_mm = assm_vol_nL / max_concentration
        max_part_transfer_vol = assm_vol_nL - vol_for_X_mm

        if max_mm_vol_nL < vol_for_X_mm:
            overflow_assm = summed.loc[summed['Transfer volume (nL)'] > max_part_transfer_vol]
            problem_wells = overflow_assm[['Plasmid name']].values
            # print(overflow_assm)
            raise Exception(
                f'Part transfer volumes exceed limits. Increase MM concentration or reduce DNA. Offending assemblies: {problem_wells}')

        return summed, max_mm_vol_nL

    def get_mm_transfers(self, assm_df):
        # Calculate how much mastermix to transfer for each assembly and add to the part_transfers df
        summed, max_mm_vol_nL = self.check_part_vols(assm_df)
        part_transfers, y = self.move_parts_to_mm(assm_df)
        summed = summed[['Assembly number', 'Destination Well', 'Plasmid name']]
        summed['Transfer volume (nL)'] = max_mm_vol_nL
        df_mm = summed
        if (summed['Transfer volume (nL)'] < 0).any():
            raise Exception("Negative water calculation detected.  Use more concentrated master mix or dilute parts.")
        else:
            df_mm['Molecule Name'] = 'MasterMix'
            df_parts_mm = part_transfers.merge(df_mm, how='outer')
            return df_parts_mm

    def get_water_transfers(self, assm_df):
        # Calculate how much water to transfer for each assembly and add to the part_transfers df
        assm_vol_nL = 1000 * self.assm_vol_uL
        part_and_mm_transfers = self.get_mm_transfers(assm_df)
        summed = part_and_mm_transfers.groupby(by=['Assembly number', 'Destination Well', 'Plasmid name']).sum()
        summed['Transfer volume (nL)'] = assm_vol_nL - summed['Transfer volume (nL)']

        df_water = pd.DataFrame(data=summed['Transfer volume (nL)']).reset_index(drop=False)
        df_water['Molecule Name'] = 'Water'
        df_parts_mm_water = pd.concat([part_and_mm_transfers, df_water], ignore_index=True)
        df_parts_mm_water = df_parts_mm_water.loc[df_parts_mm_water["Transfer volume (nL)"] > 0, :]
        return df_parts_mm_water

    def round_transfer_vols(self, assm_df):
        # Round all liquid transfers to the nearest 25 nL, and always round volumes <25 nL UP to 25.
        df = self.get_water_transfers(assm_df)
        df['Transfer volume (nL)'] = round(df['Transfer volume (nL)'] / 25) * 25
        # If anything rounds to zero, set to 25 nL
        zero_mask = (df['Transfer volume (nL)'] == 0)
        df.loc[zero_mask, 'Transfer volume (nL)'] = 25.0
        return df

    def calculate_source_volumes(self, assm_df, mm_plate=False):
        # Assign transfers to source wells and calculate dead volumes.
        # Output source_vols_sorted df with source Well_id, Molecule name, Minimum volume, and Transfer ID
        # The transfer ID shows which transfers that each source well will be assigned
        # Well ID is a unique identifier for each source well, but the well locations have not been mapped yet.  This occurs in assign_source96_wells
        df = self.round_transfer_vols(assm_df)
        logging.info(f"calculate_source_volumes: mm_plate={mm_plate}, total transfers={len(df)}")

        # Log mastermix transfers specifically
        mm_transfers = df[df['Molecule Name'] == 'MasterMix']
        if not mm_transfers.empty:
            total_mm_vol = mm_transfers['Transfer volume (nL)'].sum()
            logging.info(f"MasterMix transfers: {len(mm_transfers)} transfers totaling {total_mm_vol} nL")
            logging.debug(f"MM transfer details:\n{mm_transfers[['Transfer volume (nL)', 'Assembly number']]}")

        group_dict = {}
        SourcePlate96 = {}
        n = 0
        if mm_plate == True:
            mm_source = SourcePlate(plate_type='384PP')
            dead_vol_uL = mm_source.dead_volume_uL
            max_volume_nL = mm_source.max_volume_uL * 1000
            df = df[df["Molecule Name"].isin(["Water", "MasterMix"])]

        else:
            max_volume_nL = self.plate.max_volume_uL * 1000
            dead_vol_uL = self.plate.dead_volume_uL

        for molecule_name, group in df.groupby('Molecule Name'):
            idx_list = group.index.tolist()
            group_dict[molecule_name] = idx_list

        for molecule in group_dict.keys():
            assm_list = group_dict[molecule]
            logging.debug(
                f"Processing molecule '{molecule}': {len(assm_list)} transfers, dead_vol={dead_vol_uL}uL, max_vol={max_volume_nL}nL")

            fill_vol_nL = dead_vol_uL * 1000
            transfer_list = []
            for count, idx in enumerate(assm_list):
                transfer_vol_nL = df.loc[idx, 'Transfer volume (nL)']
                current_well = n
                logging.debug(
                    f"  Transfer {count + 1}/{len(assm_list)}: {transfer_vol_nL}nL, fill_vol={fill_vol_nL}nL, would_be={transfer_vol_nL + fill_vol_nL}nL")

                if (transfer_vol_nL + fill_vol_nL <= max_volume_nL) and count < (len(assm_list) - 1):
                    transfer_list.append(idx)
                    fill_vol_nL += transfer_vol_nL
                    logging.debug(f"    Added to current well, new fill_vol={fill_vol_nL}nL")

                elif (transfer_vol_nL + fill_vol_nL > max_volume_nL) and count == (len(assm_list) - 1):
                    SourcePlate96[current_well] = [molecule, fill_vol_nL, transfer_list.copy()]
                    logging.debug(f"    Created well {current_well}: {fill_vol_nL}nL")
                    n += 1
                    transfer_list = [idx]
                    fill_vol_nL = dead_vol_uL * 1000 + transfer_vol_nL
                    SourcePlate96[n] = [molecule, fill_vol_nL, transfer_list.copy()]
                    logging.debug(f"    Created final well {n}: {fill_vol_nL}nL")
                    n += 1

                elif count == (len(assm_list) - 1):
                    fill_vol_nL += transfer_vol_nL
                    transfer_list.append(idx)
                    SourcePlate96[current_well] = [molecule, fill_vol_nL, transfer_list.copy()]
                    logging.debug(f"    Created final well {current_well}: {fill_vol_nL}nL")
                    n += 1
                    transfer_list = []
                    fill_vol_nL = dead_vol_uL * 1000

                else:
                    SourcePlate96[current_well] = [molecule, fill_vol_nL, transfer_list.copy()]
                    logging.debug(f"    Created well {current_well}: {fill_vol_nL}nL")
                    transfer_list = [idx]
                    n += 1
                    fill_vol_nL = dead_vol_uL * 1000 + transfer_vol_nL

        source_vols = pd.DataFrame.from_dict(SourcePlate96, orient='index',
                                             columns=['Molecule Name', 'Minimum Volume (nL)', 'Transfer ID'])
        source_vols.reset_index(inplace=True)
        source_vols.rename(columns={'index': 'Well_id'}, inplace=True)
        source_vols_sorted = source_vols.sort_values(by='Molecule Name')
        # st.write('source vols sorted')
        # st.write(source_vols_sorted)
        return source_vols_sorted

    def assign_source96_wells(self, assm_df, mm_plate):
        # Maps the source wells to specific plate locations if locations are not assigned (like for master mix or water transfers usually)
        # Takes the source_vols_sorted containing source well id, molecules, volumes, and transfer IDs and converts well id into Source Well 96.
        # Returns a df where each row is one transfer, with Source well 96, molecule, and minimum volume of the source well.
        # Note, this script cannot support auto-assignment of more than 96 source wells.
        df_source_plate = self.calculate_source_volumes(assm_df, mm_plate)  # aka source_vols_sorted
        # print('df source plate')
        # print(df_source_plate)

        df_transfers = self.round_transfer_vols(assm_df)
        # print('df transfers')
        # print(df_transfers)

        if mm_plate == True:
            # mm_source = SourcePlate(plate_type='384PP')
            # max_volume_nL = mm_source.max_volume_uL * 1000
            df_transfers = df_transfers[df_transfers["Molecule Name"].isin(["Water", "MasterMix"])]

        logging.debug(f"df_source_plate (optimized wells):\n{df_source_plate}")
        logging.debug(f"df_transfers unique molecules: {df_transfers['Molecule Name'].unique()}")

        # Separate molecules with existing LUT assignments from those needing optimized well assignments
        molecules_with_lut_assignments = []
        unassigned_mols = []

        if 'Source Well 384' in df_transfers.columns:
            for molecule_name in df_transfers['Molecule Name'].unique():
                loc = df_transfers[df_transfers['Molecule Name'] == molecule_name]['Source Well 384']
                assigned_well = loc.iloc[0] if not loc.empty else None
                logging.debug(f"Molecule '{molecule_name}': found well assignment = {assigned_well}")
                if pd.isna(assigned_well):
                    unassigned_mols.append(molecule_name)
                else:
                    molecules_with_lut_assignments.append(molecule_name)
        else:
            # If no Source Well 384 assignments are present, all are unassigned
            unassigned_mols = df_transfers['Molecule Name'].unique().tolist()

        logging.info(f"Molecules with LUT assignments: {molecules_with_lut_assignments}")
        logging.info(f"Unassigned molecules (will use optimized wells): {unassigned_mols}")

        # Only assign well positions to molecules that need them (unassigned ones)
        # Filter df_source_plate to only include unassigned molecules
        unassigned_mol_counts = df_source_plate[df_source_plate['Molecule Name'].isin(unassigned_mols)]
        logging.debug(f"Unassigned molecule wells from optimize: {len(unassigned_mol_counts)}")

        if len(unassigned_mol_counts) > 96:
            raise Exception(
                'Cannot auto-assign more than 96 source well locations. Manually assign source wells in the input file.')

        # Build well assignments only for unassigned molecules
        source_plate_data = {'Source Well 96': [], 'Well_id': []}

        n = 0
        for idx, row in unassigned_mol_counts.iterrows():
            well_id = self.wells96[n]
            source_plate_data['Source Well 96'].append(well_id)
            source_plate_data['Well_id'].append(idx)
            n += 1

        # Convert to a dataframe
        source_plate_df = pd.DataFrame(source_plate_data)
        # Add source wells back to the original df_source_plate dataframe (only for unassigned molecules)
        source_plate_map = unassigned_mol_counts.merge(source_plate_df, on='Well_id', how='inner')
        # Exploded dataframe takes the Transfer ID list items and transforms each value into a new row.
        # New row for each transfer instead of each source well
        source_map_exploded = source_plate_map.explode('Transfer ID').reset_index(drop=True)
        source_map_exploded.set_index('Transfer ID', inplace=True)

        logging.info(f"Final source map: {len(source_map_exploded)} transfers mapped to {n} optimized wells")
        return source_map_exploded[['Molecule Name', 'Source Well 96', 'Minimum Volume (nL)']]

    def assign_source384(self, assm_df, df_LUT, mm_plate=False):
        # From the assigned source96 plate, convert to 386w plate
        # Map via specified quadrant (96:96 only)
        # Output dataframe with Source well 384, Source well 96, Molecule, and Min volume.
        # Note, this output will only include molecules that are being auto-mapped.  Merge with previously assigned wells with find_volumes_source384
        source96 = self.assign_source96_wells(assm_df, mm_plate)
        # print('source96')
        # print(source96)

        # assm_df, assm_num, df_LUT = self.get_assm(file)
        if mm_plate == True:
            # Handle custom mastermix starting well
            logging.debug(f"mm_plate=True, self.mm_starting_well='{self.mm_starting_well}'")
            if self.mm_starting_well:
                logging.info(f"Processing custom mastermix starting well: '{self.mm_starting_well}'")
                # Validate format
                if not self.validate_well_format(self.mm_starting_well):
                    logging.error(f"Invalid well format: {self.mm_starting_well}")
                    raise ValueError(
                        f"Invalid mastermix starting well format: '{self.mm_starting_well}'. Must be like A1, B12, P24, etc.")

                # Check if starting well is occupied
                occupied_wells = df_LUT.dropna(subset=['Source Well 384'])['Source Well 384'].tolist()
                logging.debug(f"Occupied wells from LUT: {occupied_wells}")
                if self.mm_starting_well in occupied_wells:
                    logging.error(f"Well {self.mm_starting_well} is occupied")
                    raise ValueError(
                        f"Mastermix starting well '{self.mm_starting_well}' is already occupied by another molecule.")

                # Determine quadrant from custom well
                quadrant = self.determine_well_quadrant(self.mm_starting_well)
                logging.info(f"Using custom mastermix starting well: {self.mm_starting_well} (Quadrant {quadrant})")
            else:
                # Default to quadrant 1 for mastermix
                quadrant = 1
                logging.info("Using default mastermix assignment: Quadrant 1")
        else:  # Regular source plates (not dedicated mastermix)
            # Check if we have custom mastermix starting well for regular plates
            if self.mm_starting_well:
                logging.info(f"Processing custom mastermix starting well for regular plate: '{self.mm_starting_well}'")
                # Validate format
                if not self.validate_well_format(self.mm_starting_well):
                    logging.error(f"Invalid well format: {self.mm_starting_well}")
                    raise ValueError(
                        f"Invalid mastermix starting well format: '{self.mm_starting_well}'. Must be like A1, B12, P24, etc.")

                # Check if starting well is occupied
                occupied_wells = df_LUT.dropna(subset=['Source Well 384'])['Source Well 384'].tolist()
                logging.debug(f"Occupied wells from LUT: {occupied_wells}")
                if self.mm_starting_well in occupied_wells:
                    logging.error(f"Well {self.mm_starting_well} is occupied")
                    raise ValueError(
                        f"Mastermix starting well '{self.mm_starting_well}' is already occupied by another molecule.")

                # Determine quadrant from custom well
                quadrant = self.determine_well_quadrant(self.mm_starting_well)
                logging.info(
                    f"Using custom mastermix starting well on regular plate: {self.mm_starting_well} (Quadrant {quadrant})")

            else:
                # Check if there are any well assignments in the first well of each quadrant.  If there are, skip to the next quadrant.
                if not (df_LUT['Source Well 384'] == 'A1').any():
                    quadrant = 1
                    # print("Q1")
                elif not (df_LUT['Source Well 384'] == 'A2').any():
                    quadrant = 2
                    # print("Q2")
                elif not (df_LUT['Source Well 384'] == 'B1').any():
                    quadrant = 3
                    # print("Q3")
                elif not (df_LUT['Source Well 384'] == 'B2').any():
                    quadrant = 4
                    # print("Q4")
                else:
                    raise Exception('Source map full.')

        # Handle mapping differently for custom mastermix wells (both dedicated and regular plates)
        logging.debug(f"About to handle mapping: mm_plate={mm_plate}, mm_starting_well='{self.mm_starting_well}'")
        if self.mm_starting_well:
            logging.info(f"Using custom mastermix mapping starting from {self.mm_starting_well}")
            # Use custom starting position but preserve the optimized well structure from source96
            # source96 already contains the optimized well packing from assign_source96_wells
            source384_wells = self.create_custom_mm_mapping_optimized(source96, self.mm_starting_well, df_LUT)
            source96['Source Well 384'] = source384_wells
        else:
            logging.info(f"Using standard quadrant mapping for quadrant {quadrant}")
            # Use standard quadrant mapping
            mapping, full384, full384q = self.map_96_to_384(quadrant)
            source96['Source Well 384'] = source96['Source Well 96'].map(mapping)

        source384 = source96['Source Well 384']
        source384_vols = source96.groupby('Source Well 384').first().reset_index()
        # st.write('source384_vols')
        # st.write(source384_vols)
        return source384, source384_vols

    def create_echo_csv(self, assm_df, df_LUT, source384):
        # Build the echo csv.
        transfers = self.round_transfer_vols(assm_df)
        transfer_data = transfers.merge(source384, left_index=True, right_index=True, how='outer')
        transfer_data['Source Well 384'] = transfer_data['Source Well 384_x'].combine_first(
            transfer_data['Source Well 384_y'])
        transfer_data.drop(columns=['Source Well 384_x', 'Source Well 384_y'], inplace=True, errors='ignore')
        echo_csv = transfer_data[
            ['Assembly number', 'Destination Well', 'Molecule Name', 'Concentration (ng/uL)', 'Transfer volume (nL)',
             'Source Well 384']]
        echo_csv.sort_values(by='Transfer volume (nL)', ascending=False, inplace=True)

        # Add "Source Plate" column in case run is split across multiple (esp. for mastermix)
        if self.dedicated_mm_source:
            # make new source384 plate,
            # mm_plate set to True means we are making calcs specifically for the mastermix+water plate.
            # Assumes the 384PP plate will be used with Q1
            mm_source384, mm_source384_vols = self.assign_source384(assm_df, df_LUT, mm_plate=True)

            # overwrite the mastermix+water lines
            transfer_mm = transfers.merge(mm_source384, left_index=True, right_index=True, how='outer')
            transfer_mm["Source Well 384"] = transfer_mm["Source Well 384_x"].combine_first(
                transfer_mm["Source Well 384_y"]
            )
            transfer_mm.drop(columns=["Source Well 384_x", "Source Well 384_y"], inplace=True, errors="ignore")
            # st.write(transfer_mm)
            # transfer_mm.drop(columns=['Source Well 384_x', 'Source Well 384_y'], inplace=True, errors='ignore')
            # st.write('transfer_mm')
            # st.write(transfer_mm)
            echo_csv = transfer_mm[['Assembly number', 'Destination Well', 'Molecule Name', 'Concentration (ng/uL)',
                                    'Transfer volume (nL)', 'Source Well 384']]

            # Everything defaults to "Parts_source_plate"
            echo_csv["Source Plate Name"] = self.source_plate_name
            echo_csv["Source Plate Type"] = self.plate.liquid_calibration  # "384LDV_Plus_AQ_GP"
            # For MasterMix or Water, assign "384PP_Mastermix"
            mm_idx = echo_csv["Molecule Name"].isin(["MasterMix", "Water"])
            echo_csv.loc[mm_idx, "Source Plate Name"] = "384PP_Mastermix"
            echo_csv.loc[mm_idx, "Source Plate Type"] = "384PP_Plus_AQ_BP"

        else:
            # No separate source plate, so everything is "Parts_source_plate"
            echo_csv["Source Plate Name"] = self.source_plate_name
            echo_csv["Source Plate Type"] = self.plate.liquid_calibration

        return echo_csv

    def find_volumes_source384(self, assm_df, df_LUT):
        # Prepare dataframes for plotting source plates
        # Merge the dataframes from auto-assigned wells (assign_source384) and wells that were assigned previously.
        # Source well volumes and locations have already been assigned -- just compile

        source_vol_df = self.calculate_source_volumes(assm_df, mm_plate=False)[['Molecule Name', 'Minimum Volume (nL)']]
        # st.write('source_vol_df')
        # st.write(source_vol_df)

        part_mapping = self.round_transfer_vols(assm_df)[['Molecule Name', 'Source Well 384']].dropna()
        part_mapping['Source Plate Name'] = self.source_plate_name

        source_plates = []
        if self.dedicated_mm_source == True:
            mm_source384, mm_source384_vols = self.assign_source384(assm_df, df_LUT,
                                                                    mm_plate=True)  # Get the updated well volumes and assignments for mastermix
            mm_source384_vols['Source Plate Name'] = "384PP_Mastermix"  # Give a unique plate name
            # st.write ('mm_source384_vols')
            # st.write(mm_source384_vols)
            source_vol_df = source_vol_df.loc[  # Remove mastermix and water from the df
                ~source_vol_df['Molecule Name'].isin(['MasterMix', 'Water'])
            ]

            # st.write('source_vol_df')
            # st.write(source_vol_df)

            source384, source384_vols = self.assign_source384(assm_df, df_LUT)
            source384_vols = source384_vols.loc[  # Remove mastermix and water from the df
                ~source384_vols['Molecule Name'].isin(['MasterMix', 'Water'])
            ]
            # st.write('source384_vols')
            # st.write(source384_vols)
            source_plates.append(mm_source384_vols)

        else:
            source384, source384_vols = self.assign_source384(assm_df, df_LUT)
            # st.write('source384_vols')
            # st.write(source384_vols)

        # st.write('part_mapping')
        # st.write(part_mapping)

        parts_mapped_vols = source_vol_df.merge(part_mapping, on='Molecule Name').groupby(
            'Source Well 384').first().reset_index()

        all_source_vols = pd.concat([source384_vols, parts_mapped_vols])
        source_plates.append(all_source_vols)
        # st.write("all source vols")
        # st.write(all_source_vols)
        return source_plates

    def find_mm(self, assm_df, assm_num):
        # Calculate the mastermix recipe
        summed, max_mm_vol_nL = self.check_part_vols(assm_df)
        # assm_df, assm_num, z = self.get_assm(file)
        assm_vol_nL = 1000 * self.assm_vol_uL

        source_vol_df = self.calculate_source_volumes(assm_df, mm_plate=self.dedicated_mm_source)
        volume_mm_df = source_vol_df.groupby('Molecule Name', as_index=False).sum()

        if 'MasterMix' in volume_mm_df['Molecule Name'].values:
            volume_mm = volume_mm_df.loc[volume_mm_df['Molecule Name'] == 'MasterMix', 'Minimum Volume (nL)'].iloc[0]
            volume_mm = volume_mm + volume_mm * self.mm_percent_extra
        elif self.echo_mm_transfer == False:
            # if no mastermix found, use a fallback calculation
            volume_mm = (assm_num * max_mm_vol_nL) + (assm_num * max_mm_vol_nL) * self.mm_percent_extra
        else:
            raise Exception('Error: Mastermix not found.')

        print('Mastermix setup')
        st.write('Total volume for mastermix (uL):', round((volume_mm / 1000), 2))

        if volume_mm:
            enz_vol_uL = (volume_mm / 1000) * (0.5 / 10)
            buf_vol_uL = round((volume_mm / 1000) / 10, 2)
            st.write('10X enzyme buffer volume (uL): ', buf_vol_uL)
            st.write('Type IIs Restriction Enzyme volume (uL):', round(enz_vol_uL, 2))
            st.write('Ligase Enzyme volume (uL):', round(enz_vol_uL, 2))
            atp_vol_uL = 0
        if self.add_atp:
            atp_vol_uL = (volume_mm / 1000) / self.atp_mM
            st.write('ATP volume (uL):', round(atp_vol_uL, 2))

        # Show volumes for parts_in_mm
        _, parts_in_mm = self.move_parts_to_mm(assm_df)
        transfers = self.get_part_transfers(assm_df)
        all_part_vols = []  # Initialize empty list regardless
        if len(parts_in_mm) > 0:
            for part in parts_in_mm:
                # find the transfer volume for this part
                part_trnsf_vol_nL = transfers.loc[transfers['Molecule Name'] == part, 'Transfer volume (nL)'].values[0]
                # total_part_vol = (part_trnsf_vol*assm_num) + (part_trnsf_vol*assm_num)*self.mm_percent_extra
                total_part_vol = (part_trnsf_vol_nL / 1000) / self.assm_vol_uL * (volume_mm / 1000)
                all_part_vols.append(total_part_vol)
                st.write(part, " volume (uL): ", round(total_part_vol, 2))

        water = (volume_mm / 1000) - buf_vol_uL - (2 * enz_vol_uL) - atp_vol_uL
        if len(parts_in_mm) > 0:
            for part_vol in all_part_vols:
                water = water - part_vol

        st.write('Water volume (uL) ', round(water, 2))

        # Create a dataframe of master mix details
        mm_data = {
            'Component': ['MasterMix', '10X enzyme buffer', 'Type IIs Enzyme', 'Ligase Enzyme', 'ATP',
                          'Water'] + parts_in_mm,
            'Volume_uL': [
                             round((volume_mm / 1000), 2),
                             buf_vol_uL,
                             round(enz_vol_uL, 2),
                             round(enz_vol_uL, 2),
                             round(atp_vol_uL, 2),
                             round(water, 2)
                         ] + [round(part, 2) for part in
                              all_part_vols]
        }

        mm_df = pd.DataFrame(mm_data)
        return mm_df

    def record(self, table):
        Job = input('Job name: ')
        Sample = input('Sample type (primers, plasmid, water, etc.): ')
        Version = input('File version number: ')
        prefix = r"C:\Users\egar1\OneDrive\Documents\GDEC\Design\24\j010_Hodges\Assemblies\assmX"
        suffix = f'EchoCSV_{Job}_{Sample}_{Version}.csv'
        outfile = prefix + suffix
        table.to_csv(outfile)
        print(f'File saved {outfile}')

    def plot_384_well_plate(self, volumes, molecule_names=None, max_width=10):
        rows = 'ABCDEFGHIJKLMNOP'
        cols = [str(i) for i in range(1, 25)]
        plate_map = np.zeros((16, 24), dtype=float)

        for well, vol in volumes.items():
            if vol > 0:
                row_idx = rows.index(well[0])
                col_idx = int(well[1:]) - 1
                plate_map[row_idx, col_idx] = vol

        fig, ax = plt.subplots(figsize=(24, 16))
        cax = ax.matshow(plate_map, cmap="viridis", alpha=0.8)
        fig.colorbar(cax, label="Volume (nL)", fraction=0.03, pad=0.04)

        for i in range(16):
            for j in range(24):
                well_label = rows[i] + str(j + 1)
                volume = plate_map[i, j]

                text_lines = []
                if volume > 0:
                    text_lines.append(f"{int(volume)} nL")
                    if molecule_names and well_label in molecule_names:
                        wrapped_name = "\n".join(
                            textwrap.wrap(molecule_names[well_label], width=max_width - 1)
                        )
                        text_lines.append(wrapped_name)
                    text = "\n".join(text_lines)
                    ax.text(j, i, text, va='center', ha='center', color="black", fontsize=10)
                else:
                    ax.text(j, i, "", va='center', ha='center', color="black", fontsize=10)

        ax.set_xticks(np.arange(-0.5, 24, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, 16, 1), minor=True)
        ax.grid(which="minor", color="gray", linestyle='-', linewidth=0.5)
        ax.set_xticks(range(24))
        ax.set_yticks(range(16))
        ax.set_xticklabels(cols, fontsize=14)
        ax.set_yticklabels(rows, fontsize=14)
        ax.tick_params(top=False, bottom=False, left=False, right=False, labeltop=True, labelbottom=False)
        plt.title("384-Well Plate Source Volumes")
        plt.tight_layout()
        return fig

    def get_final_assignments(processor, assm_df):
        # Prepares a dataframe to plot the destination wells.
        # First, get the full assembly DataFrame from get_assm
        # assm_df, assm_num, z = processor.get_assm(file)

        # 'assm_df' should have 'Assembly number', 'Plasmid name', and 'Destination Well' columns.
        # Because multiple parts lead to multiple rows per assembly, we drop duplicates.
        final_df = assm_df[['Assembly number', 'Plasmid name', 'Destination Well']].drop_duplicates(
            subset='Assembly number')

        # Ensure it is sorted by Assembly number for readability
        final_df.sort_values(by='Assembly number', inplace=True)
        final_df.reset_index(drop=True, inplace=True)
        # st.write(final_df)

        return final_df

    def plot_destination_plate(self, final_df):
        # Use the instance's destination_plate_type instead of hardcoded parameter
        plate_type = self.destination_plate_type

        if plate_type == '96w':
            rows = 'ABCDEFGH'
            cols = list(range(1, 13))  # 12 columns
            plate_map = np.empty((8, 12), dtype=object)
            plate_map[:] = ''  # Initialize with empty strings
            figsize = (12, 8)
            title = "96-Well Destination Plate"
        else:  # 384w
            rows = 'ABCDEFGHIJKLMNOP'
            cols = list(range(1, 25))  # 24 columns
            plate_map = np.empty((16, 24), dtype=object)
            plate_map[:] = ''  # Initialize with empty strings
            figsize = (24, 16)
            title = "384-Well Destination Plate"

        # Populate plate_map with plasmid names
        for i, row in final_df.iterrows():
            well = row['Destination Well']
            plasmid = row['Plasmid name']
            row_letter = well[0]
            col_number = int(well[1:])
            row_idx = rows.index(row_letter)
            col_idx = col_number - 1
            plate_map[row_idx, col_idx] = plasmid

        fig, ax = plt.subplots(figsize=figsize)
        num_rows, num_cols = plate_map.shape

        ax.set_xticks(np.arange(-0.5, num_cols, 1), minor=True)
        ax.set_yticks(np.arange(-0.5, num_rows, 1), minor=True)
        ax.grid(which="minor", color="gray", linestyle='-', linewidth=0.5)

        # Set ticks (before inverting y-axis)
        ax.set_xticks(range(num_cols))
        ax.set_yticks(range(num_rows))
        ax.set_xticklabels(cols, fontsize=14)
        ax.set_yticklabels(list(rows), fontsize=14)

        # Invert the y-axis so that 'A' is at the top
        ax.invert_yaxis()

        # Now that we've inverted the y-axis, set the tick parameters so that
        # column numbers appear at the top.
        ax.tick_params(top=True, bottom=False, left=True, right=False,
                       labeltop=True, labelbottom=False)

        # Add plasmid names
        for i in range(num_rows):
            for j in range(num_cols):
                text = plate_map[i, j]
                if text:
                    wrapped_text = "\n".join(textwrap.wrap(text, width=10))
                    ax.text(j, i, wrapped_text, va='center', ha='center', fontsize=12)

        ax.set_title(title, fontsize=20)
        plt.tight_layout()
        return fig


def map_384w():
    # Create a list of all wells in a 384w plate by quadrant.
    rows = 'ABCDEFGHIJKLMNOP'
    cols = list(range(1, 25))
    oddCols = cols[::2]
    evenCols = cols[1::2]
    aRows = rows[::2]
    bRows = rows[1::2]

    full384q = []
    # Q1 (aRows, oddCols)
    for j in oddCols:
        for i in aRows:
            full384q.append(i + str(j))
    # Q2 (aRows, evenCols)
    for j in evenCols:
        for i in aRows:
            full384q.append(i + str(j))
    # Q3 (bRows, oddCols)
    for j in oddCols:
        for i in bRows:
            full384q.append(i + str(j))
    # Q4 (bRows, evenCols)
    for j in evenCols:
        for i in bRows:
            full384q.append(i + str(j))
    return full384q


def map_384w_columns():
    rows = 'ABCDEFGHIJKLMNOP'
    cols = list(range(1, 25))
    full384_col = []
    for col in cols:
        for row in rows:
            full384_col.append(row + str(col))
    return full384_col

def print_to_order(primer_df, output_dir):

    full384q = map_384w_columns()
    output_list = []
    primer_df = pd.read_excel('primer_list.xlsx')
    primer_wells = primer_df['Well'].tolist()
    for well in full384q:
        if well in primer_wells:
            sample = primer_df.loc[primer_df['Well'] == well].iloc[0]
            output_list.append({
                'Row': sample['Well'][0],
                'Column': sample['Well'][1:],
                'Name': sample['Sample'],
                "5' Mod": "",
                'Sequence': sample['Sequence'],
                "3' Mod": ""
            })
        else:
            output_list.append({
                'Row': well[0],
                'Column': well[1:],
                'Name': "",
                "5' Mod": "",
                'Sequence': "",
                "3' Mod": ""
            })

    output_df = pd.DataFrame(output_list)

    output_df.to_excel("primers_to_order.xlsx", index=False)
