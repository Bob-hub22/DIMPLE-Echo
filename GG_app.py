#app.py was working as of 12/20/24
import streamlit as st
import textwrap
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import io
import zipfile
import datetime
import os
import logging

# Configure logging
logging.basicConfig(
    level=logging.DEBUG,
    format='%(asctime)s - %(levelname)s - %(message)s',
    handlers=[
        logging.FileHandler('echo_debug.log'),
        logging.StreamHandler()
    ]
)

from Echo_GG import (
    AssemblyProcessor,
    SourcePlate,
    map_384w
)


st.set_page_config(layout='wide')
st.title("Echo Programmer: Golden Gate")
st.write("Upload an Excel file to generate the Echo CSV, Source Plate Map, and Master Mix details.")

# Helper function to generate unique filenames
def generate_unique_filename(job_id, category, extension='csv'): #version,
    timestamp = datetime.datetime.now().strftime("%Y%m%d%H%M%S")
    return os.path.join(f'{job_id}_{category}_{timestamp}.{extension}')

# Job Information Section
#st.header("Run Name")

# Download Template
st.download_button(
    label="Download Excel Template",
    data=open("template.xlsx", "rb"),
    file_name="Liquid_Handler_Template.xlsx",
    mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
)

uploaded_file = st.file_uploader("Upload your filled Excel file:", type=["xlsx"])


with st.form(key='job_info_form'):
    job_id = st.text_input("Run name", help="Enter a description for file naming.",
                           value=st.session_state.get('job_id', ''))
    st.session_state['job_id'] = job_id

    if uploaded_file:
        #st.write("Processing your file...")

        try:
            #st.write('##')
            st.header("Assembly Parameters")

            # Assembly Volume (uL)
            assembly_volume_uL = st.number_input(
                "Assembly Volume (uL)",
                min_value=0.1,
                max_value=100.0,
                value=2.0,
                step=0.1,
                help="Total volume of each assembly reaction."
            )

            # Fmol Vector per Reaction
            fmol_vector = st.number_input(
                "Fmol Vector per Reaction",
                min_value=0.1,
                max_value=100.0,
                value=assembly_volume_uL*2.0,
                step=0.1,
                help="Femtomoles of vector DNA per reaction. 2 fmol/uL is recommended"
            )

            # Insert to Vector Ratio
            insert_vector_ratio = st.number_input(
                "Insert to Vector Ratio",
                min_value=0.1,
                max_value=10.0,
                value=1.0,
                step=0.1,
                help="Molar ratio of insert DNA to vector DNA."
            )

            # Source Plate Type
            source_plate_type = st.selectbox(
                "Source Plate Type",
                options=["384LDVPlus", "384PP"],
                index=0,
                help="Select the type of source plate."
            )

            # Source Plate Name
            source_plate_name = st.text_input("Source Plate Name",
                                              value = 'Source Plate 1',
                                              help="Enter a plate name."
            )

            
            # Destination Plate Type
            destination_plate_type = st.selectbox(
                "Destination Plate Type",
                options=["384w", "96w"],
                index=0,
                help="Select the type of destination plate."
            )

            use_quadrants = False
            #if destination_plate_type == "384w":
            use_quadrants = st.checkbox(
                "Use Quadrants for 384-well Destination Plate",
                value=True,
                help="If selected and using 384w, assigns wells in a quadrant-based pattern."
            )
                #if use_quadrants == True:
            set_destination_quadrant = st.number_input(
                "Set starting quadrant for destination wells",
                min_value=1,
                max_value=4,
                value=1,
                step=1,
                help="Which starting quadrant to use for assemblies."
            )



            

            st.write('##')
            st.header("Master Mix Parameters")

            # Echo MM Transfer
            echo_mm_transfer = st.checkbox(
                "Echo-compatible Master Mix Transfer",
                value=True,
                help="If selected, uses constraints suitable for Echo-based MM transfers."
            )

            # Supplement ATP
            add_atp = st.checkbox(
                "Supplement ATP",
                value=False,
                help="Check if you want to supplement ATP to a final concentration of 1 mM in the reaction."
            )

            # ATP concentration - always visible
            atp_mM = st.number_input(
                "ATP Stock Concentration (mM)",
                min_value=1,
                max_value=1000,
                value=50,
                step=1,
                help="Concentration of ATP stock solution in mM."
            )

            # Vector DNA in the Master Mix
            vector_in_mm = st.checkbox(
                "Include Vector DNA in Master Mix",
                value=False,
                help="Check if vector DNA is included in the master mix."
            )

            # Other Parts in Master Mix
            df_parts = pd.read_excel(uploaded_file, sheet_name='LUT')
            dna_parts_list = df_parts['Molecule Name'].unique().tolist()

            parts_in_mm = st.multiselect(
                "Other Parts to Include in Master Mix",
                options=dna_parts_list,
                default=[],
                help="Select any other DNA parts to include in the master mix."
            )

            # Calculate lowest mm concentration automatically
            calculate_lowest_mm = st.checkbox(
                "Automatically Calculate Lowest Master Mix Concentration",
                value=True,
                help="If selected, the code calculates the minimal concentration for the master mix."
            )

            mm_fold_conc = None
            if not calculate_lowest_mm:
                mm_fold_conc = st.number_input(
                    "Master Mix Fold Concentration",
                    min_value=1.0,
                    max_value=100.0,
                    value=2.0,
                    step=0.5,
                    help="Specify the fold concentration of the master mix if not automatically calculated."
                )

            # Master mix percent extra
            mm_percent_extra = st.number_input(
                "Extra Master Mix Volume (%)",
                min_value=0.0,
                max_value=1.0,
                value=0.15,
                step=0.01,
                help="Fraction of extra master mix volume to prepare (e.g. 0.15 = 15% extra)."
            )

            dedicated_mm_source = st.checkbox(
                "Mastermix dedicated source plate",
                value=False,
                help="If checked, MasterMix and Water will be placed on a separate 384PP source plate."
            )

            # Master mix starting well selection - create dropdown with all 384-well options
            def generate_384_wells():
                """Generate all 384-well positions A1-P24"""
                wells = []
                rows = 'ABCDEFGHIJKLMNOP'
                for row in rows:
                    for col in range(1, 25):
                        wells.append(f"{row}{col}")
                return wells
            
            well_options = ["Autoassign"] + generate_384_wells()
            
            mm_starting_well_selection = st.selectbox(
                "Master Mix Starting Well Assignment",
                options=well_options,
                index=0,
                help="Choose starting well for master mix and water placement. 'Autoassign' uses available quadrants automatically."
            )
            
            # Set mm_starting_well based on selection
            mm_starting_well = None if mm_starting_well_selection == "Autoassign" else mm_starting_well_selection

            # Set starting well
            #wells = map_384w()
            #mm_starting_well = st.selectbox(
            #    "Select starting source well for mastermix",
            #    options=wells,
            #    index=0,
            #    help="Select starting well. Wells will be assigned by quadrant"
            #)


        except Exception as e:
            st.error(f"Error processing file!!!!: {e}")

    else:
        st.info('Please upload the assembly template file to begin.')

    submit_job_info = st.form_submit_button("Build Echo sheets")

if submit_job_info:

    if not uploaded_file:
        st.error('Please upload the assembly template file.')
    
    else:
        # Initialize the processor with the selected parameters
        try:
            # Initialize variables that will be used later
            mm_df = None
            echo_csv = None
            final_df = None
            source_plate_vols = None
            source_vols_final = None
            source_images = []
            
            processor = AssemblyProcessor(
                plate_type=source_plate_type,
                assm_vol_uL=assembly_volume_uL,
                fmol=fmol_vector,
                insert_vector_ratio=insert_vector_ratio,
                destination_plate_type=destination_plate_type,
                use_quadrants=use_quadrants,
                echo_mm_transfer=echo_mm_transfer,
                add_atp=add_atp,
                atp_mM=atp_mM,
                vector_in_mm=vector_in_mm,
                parts_in_mm=parts_in_mm,
                calculate_lowest_mm=calculate_lowest_mm,
                mm_percent_extra=mm_percent_extra,
                mm_fold_conc=mm_fold_conc,
                set_destination_quadrant=set_destination_quadrant,
                dedicated_mm_source=dedicated_mm_source,
                source_plate_name=source_plate_name,
                mm_starting_well=mm_starting_well
                
            )
    
            st.write('##')
    
            with st.spinner("Generating Echo CSV"):
                # Process and display results
                # Ensure file pointer at start
                #uploaded_file.seek(0)
                #part_transfers = processor.get_part_transfers(uploaded_file)
                print('1')
    
                uploaded_file.seek(0)
                logging.info("About to call processor.get_assm()")
                try:
                    assm_df, assm_num, df_LUT = processor.get_assm(uploaded_file)
                    logging.info(f"Successfully got assm_df with {len(assm_df)} rows, assm_num={assm_num}")
                except Exception as e:
                    logging.error(f"Error in processor.get_assm(): {e}")
                    logging.error(f"Error type: {type(e)}")
                    import traceback
                    logging.error(f"Traceback: {traceback.format_exc()}")
                    raise
                print('1.2')
                uploaded_file.seek(0)
                source_volumes_df = processor.calculate_source_volumes(assm_df)
                print('1.3')
                uploaded_file.seek(0)
                source_plate_data, source_plate_vols = processor.assign_source384(assm_df, df_LUT)
                print('1.4')
    
            uploaded_file.seek(0)
            source_vols_final = processor.find_volumes_source384(assm_df, df_LUT)
            print('2')
            # Check for DNA concentration warnings
            uploaded_file.seek(0)
            part_transfers = processor.get_part_transfers(assm_df)
            low_volume_parts = part_transfers[part_transfers['Transfer volume (nL)'] < 25]
            
            uploaded_file.seek(0)
            print("DEBUG: About to call create_echo_csv.")
            try:
                echo_csv = processor.create_echo_csv(assm_df, df_LUT, source_plate_data)
            except Exception as e:
                import traceback
    
                traceback.print_exc()
                st.error(f"Exception in create_echo_csv: {str(e)}")
                raise
    
            uploaded_file.seek(0)
            final_df = processor.get_final_assignments(assm_df)
    
            st.subheader("Echo CSV")
            st.dataframe(echo_csv)
            
            # Display DNA concentration warnings if any
            if not low_volume_parts.empty:
                st.warning("⚠️ **DNA Concentration Warning**")
                st.write("The following DNA parts have calculated ideal transfer volumes below 25 nL, indicating they may be too concentrated:")
                
                warning_df = low_volume_parts[['Molecule Name', 'Transfer volume (nL)', 'Concentration (ng/uL)']].drop_duplicates()
                warning_df['Programmed Transfer Volume (nL)'] =  25 #warning_df['Transfer volume (nL)'].round(1)
                warning_df = warning_df.rename(columns={'Transfer volume (nL)': 'Ideal Transfer Volume (nL)'})
                
                st.dataframe(warning_df[['Molecule Name', 'Ideal Transfer Volume (nL)', 'Programmed Transfer Volume (nL)', 'Concentration (ng/uL)']])
                
                st.info("**Recommendation**: Consider diluting these DNA parts to achieve transfer volumes closer to 25-100 nL for better accuracy.")
                st.info("**Note**: All transfer volumes below 25 nL have been rounded up to 25 nL minimum in the Echo CSV above.")
    
    
    
            # After generating echo_csv, final_df, mm_df, source_plate_vols, etc.
            st.session_state['echo_csv'] = echo_csv
            st.session_state['final_df'] = final_df
            st.session_state['source_plate_vols'] = source_plate_vols
            st.session_state['source_vols_final'] = source_vols_final
    
            #st.download_button(
             #   label="Download Echo CSV",
              #  data=st.session_state['echo_csv'].to_csv(index=False),
               # file_name=generate_unique_filename(job_id=job_id, category='Echo_Transfer', extension='csv'),  #"Echo_Transfer.csv"
                #mime="text/csv"
            #)
    
            st.write('##')
            st.subheader("Master Mix Details")
            uploaded_file.seek(0)
            with st.spinner("Creating Master Mix"):
                mm_df = processor.find_mm(assm_df, assm_num)
                st.session_state['mm_df'] = mm_df
                # Add a download button for the mm_df
            #st.download_button(
             #   label="Download Master Mix Details CSV",
              #  data=st.session_state['mm_df'].to_csv(index=False),
               # file_name=generate_unique_filename(job_id=job_id, category="Master_Mix_Details", extension='csv'),
                #mime="text/csv"
            #)
    
            # Visualization
            source_images = []
            st.write('##')
            st.subheader("Source Plate Setup")
            with st.spinner("Drawing plate maps"):
                for i, n in enumerate(source_vols_final):
                    volumes = dict(zip(n['Source Well 384'], n['Minimum Volume (nL)']))
                    molecule_names = dict(zip(n['Source Well 384'], n['Molecule Name']))
                    fig_source = processor.plot_384_well_plate(volumes, molecule_names, max_width=10)
    
                    # Save the image to a BytesIO buffer
                    img_buffer_source = io.BytesIO()
                    fig_source.savefig(img_buffer_source, format='png')
                    img_buffer_source.seek(0)
    
                    # Append the buffer and a corresponding filename to the list
                    source_images.append((f"Source_Plate_{i + 1}.png", img_buffer_source.getvalue()))
    
                    # Display the plot in Streamlit
                    st.pyplot(fig_source)
    
            #st.write('##')
            #st.subheader("Source Plate Map")
            #st.dataframe(source_plate_vols)
    
            #st.download_button(
             #   label="Download Source Plate Map",
              #  data=st.session_state['source_plate_vols'].to_csv(index=False),
               # file_name=generate_unique_filename(job_id=job_id, category="Source_Plate_Map", extension='csv'),
                #mime="text/csv"
            #)
    
            st.write('##')
            st.subheader("Final Destination Plate Assignments")
            fig_dest = processor.plot_destination_plate(final_df)
    
            img_buffer_dest = io.BytesIO()
            fig_dest.savefig(img_buffer_dest, format='png')
            img_buffer_dest.seek(0)
            with st.spinner("Drawing plate maps"):
                st.pyplot(fig_dest)
    
            #st.dataframe(final_df)
            #st.download_button(
             #   label="Download Final Plate Assignments",
              #  data=st.session_state['final_df'].to_csv(index=False),
               # file_name=generate_unique_filename(job_id=job_id, category="Final_Plate_Assignments", extension='csv'),
                #mime="text/csv"
            #)
    
            params_dict = {
                "plate_type": processor.plate.plate_type,
                "assembly_volume_uL": processor.assm_vol_uL,
                "fmol": processor.fmol,
                "insert_vector_ratio": processor.insert_vector_ratio,
                "destination_plate_type": processor.destination_plate_type,
                "use_quadrants": processor.use_quadrants,
                "echo_mm_transfer": processor.echo_mm_transfer,
                "add_atp": processor.add_atp,
                "atp_mM": processor.atp_mM,
                "vector_in_mm": processor.vector_in_mm,
                "parts_in_mm": processor.parts_in_mm,
                "calculate_lowest_mm": processor.calculate_lowest_mm,
                "mm_percent_extra": processor.mm_percent_extra,
                "mm_fold_conc": processor.mm_fold_conc,
                "set_destination_quadrant": processor.set_destination_quadrant,
            }
            params_str = "\n".join(f"{k}={v}" for k, v in params_dict.items())
    
    
        except Exception as e:
            st.error(f"Error processing file 1: {e}")
    
    
        # Only show ZIP download if we have results to download
        if echo_csv is not None or mm_df is not None:
            st.write("##")
            st.subheader("Download All Results as ZIP")
    
            # We'll create a BytesIO buffer and write all CSVs into a zip file in memory
            zip_buffer = io.BytesIO()
            with zipfile.ZipFile(zip_buffer, "w") as zf:
                # Add Echo CSV (only if successfully created)
                if echo_csv is not None:
                    print("DEBUG: About to call zf.writestr(...)")
                    zf.writestr(generate_unique_filename(job_id=job_id, category='Echo_Transfer', extension='csv'), echo_csv.to_csv(index=False))
                # Add Source Plate Map (only if successfully created)
                if source_plate_vols is not None:
                    zf.writestr(generate_unique_filename(job_id=job_id, category="Source_Plate_Map", extension='csv'), source_plate_vols.to_csv(index=False))
                # Add Final Plate Assignments (only if successfully created)
                if final_df is not None:
                    zf.writestr(generate_unique_filename(job_id=job_id, category="Final_Plate_Assignments", extension='csv'), final_df.to_csv(index=False))
                # Add Master Mix Details (only if mm_df was successfully created)
                if mm_df is not None:
                    zf.writestr(generate_unique_filename(job_id=job_id, category="Master_Mix_Details", extension='csv'), mm_df.to_csv(index=False))
                # Image files: write binary PNG data
                # Add source plate images (only if they exist)
                for filename, img_data in source_images:
                    zf.writestr(generate_unique_filename(job_id=job_id, category=filename[:-4], extension='png'), img_data)
                # Add destination plate image (only if it exists)
                if 'img_buffer_dest' in locals():
                    zf.writestr(generate_unique_filename(job_id=job_id, category="Destination_Plate", extension='png'), img_buffer_dest.getvalue())
                #Add parameters summary file
                zf.writestr(
                    generate_unique_filename(job_id=job_id, category="ParametersUsed", extension="txt"),
                    params_str
                )
                #Add input file
                uploaded_file.seek(0)  # Ensure the file pointer is at the start
                zf.writestr(
                    generate_unique_filename(job_id=job_id, category="Input", extension="xlsx"),
                    uploaded_file.read()
                )
            zip_buffer.seek(0)
    
            # Provide a download button for the zip
            st.download_button(
                label="Download All Results (ZIP)",
                data=zip_buffer.getvalue(),
                file_name=generate_unique_filename(job_id=job_id, category="Echo_Files", extension='zip'),
                mime="application/zip"
            )