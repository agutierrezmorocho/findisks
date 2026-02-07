#####################################################################################################################################################################################
# Main.py que maneja la organización y ejecución de comandos para estudiar la presencia de obeliscos
#####################################################################################################################################################################################
#
# La idea principal es que el programa reciba la carpeta en la que se encuentran los archivos de las lecturas crudas
# del proyecto, es decir que el directorio de entrada tendrá subcarpetas para cada archivo de lecturas,
# en la que se encuentran los archivos fastq que deben ser accedidos por el programa para utilizar posteriormente
# la limpieza de lecturas y demás. 
#
# El paso inicial más importante que hay que llevar a cabo es la organización de directorios:
# 01_raw_reads 02_clean_reads 03_mapping 04_reference
# Estas carpetas deben ser creadas a partir de los datos que aporta el usuario, por ejemplo la referencia 
# que aporta el usuario se integra en la carpeta 04_reference y las lecturas crudas se integran en 01_raw_reads. 
# 
# Ideas adicionales: 
#       - Los archivos necesarios para ver los mapeos se podrían extraer en otra carpeta 06_results. Dentro
#         de esta carpeta estarían los archivos necesarios para visualizar el mapeo (_sorted.bam .bam.bai
#         y la referencia de los obeliscos)
#
#       - Habría que buscar si hay alguna otra forma en la que se pueda visualizar el mapeo, inlcuso ver 
#         si existe alguna forma de generar reportes en html con el mapeo.
#
#####################################################################################################################################################################################

# Importando los móculos necesarios
import os # Este paquete nos permite manejar las rutas de archivos en python
import subprocess # Este paquete se utiliza para ejecutar comandos en la terminal desde Python
import sys # Este paquete se puede utilizar para manejar la salida estándar y los errores de los programas
from argparse import ArgumentParser # Este paquete se utiliza para manejar los datos que se le piden al usuario
import logging # Este paquete permite manejar los logs y mensajes del pipeline en un archivo de texto para mejorar el seguimiento de mensajes y errores a lo largo del pipeline
import utils # Importing the tools from the utils.py file (this must be in the same directory as main.py)

def main():
    # Se definen los argumentos que se le pedirán al usario
    argument_parser = ArgumentParser(description="This pipeline analyzes the presence of obelisks in metagenomic proyects. Using fastp for cleaning raw reads, bowtie2 for mapping and samtools for indexing the mapping files.")
    argument_parser.add_argument('-i', '--input_dir', required=True, help='Input directory that contains subdirectories for each SRA sample with ra fastq files.')
    argument_parser.add_argument('-o', '--output_dir', required=True, help='Name of the output directory where the results files are going to be stored.')
    argument_parser.add_argument('-r', '--reference', required=True, help='Path to the reference obelisk sequences in fasta format.')
    argument_parser.add_argument('--min_qual', help='Minimal quality score for fastp. [Int]', default=30)
    argument_parser.add_argument('-t', '--threads', help='Number of threads to use for the mapoping. [int]', default=4)
    argument_parser.add_argument('--index_prefix', help='The prefix for the indexed reference files. [str]', default='obelisk_ref')
    
    arguments = argument_parser.parse_args()
    
    input_directory = arguments.input_dir
    output_directory = arguments.output_dir
    ref_path = arguments.reference
    threads = int(arguments.threads)
    index_prefix = arguments.index_prefix

    #raw_reads_dir = os.path.join(output_directory, '01_raw_reads')
    clean_reads_dir = os.path.join(output_directory, '01_clean_reads')
    mapping_dir = os.path.join(output_directory, '02_mapping')
    reference_dir = os.path.join(output_directory, '03_reference')
    indexed_ref_dir = os.path.join(output_directory, '03_reference', 'indexed_reference')
    index_path = os.path.join(indexed_ref_dir, index_prefix)

    # Creating the general output directory
    os.makedirs(output_directory, exist_ok=True)

    # Directory for the log files
    log_dir = os.path.join(output_directory, 'logs')
    os.makedirs(log_dir, exist_ok=True)

    # General log configuration
    logging.basicConfig(
        filename= os.path.join(log_dir, 'general_log.txt'),
        level=logging.INFO,
        format='%(asctime)s - %(message)s'
    )

    # Log file names and handlers
    fastp_log_handler = open(os.path.join(log_dir, 'fastp_log.txt'), 'a')
    bowtie2_log_handler = open(os.path.join(log_dir, 'bowtie2_log.txt'), 'a')
    bowtie2_index_log_handler = open(os.path.join(log_dir, 'bowtie2_index_log.txt'), 'a')
    samtools_log_handler = open(os.path.join(log_dir, 'samtools_log.txt'), 'a')


    # Program start log message and logo
    print('''
    
    ███████╗██╗███╗░░██╗██████╗░██╗░██████╗██╗░░██╗░██████╗
    ██╔════╝██║████╗░██║██╔══██╗██║██╔════╝██║░██╔╝██╔════╝
    █████╗░░██║██╔██╗██║██║░░██║██║╚█████╗░█████═╝░╚█████╗░
    ██╔══╝░░██║██║╚████║██║░░██║██║░╚═══██╗██╔═██╗░░╚═══██╗
    ██║░░░░░██║██║░╚███║██████╔╝██║██████╔╝██║░╚██╗██████╔╝
    ╚═╝░░░░░╚═╝╚═╝░░╚══╝╚═════╝░╚═╝╚═════╝░╚═╝░░╚═╝╚═════╝░
    ''')
    print('OBELISK PRESENCE ANALYSIS PIPELINE STARTED\n')
    logging.info('\nObelisk Presence Analysis Pipeline started')

    # Identify the samples 
    samples = os.listdir(input_directory)
    print(f'Number of samples found: {len(samples)}\n')

    # --- REFERENCE INDEXING ---

    # Creating the index for the reference of the obelisk sequences
    print('--> Step 1: Preparing the reference index for the obelisk sequences...')
    logging.info('Creating the reference index for the obelisk sequences...')
    os.makedirs(indexed_ref_dir, exist_ok=True)
    try:
        if os.path.exists(f'{index_path}.1.bt2'): # Check if the indexed files already exist
            print(f'Indexed reference files already exist. Skipping indexing step.\n')
            logging.info('Indexed reference files already exist. Skipping indexing step.')       
        else:
            bowtie2_code = utils.build_bowtie2_index(
                ref_path,
                index_path,
                threads,
                stdout=bowtie2_index_log_handler,
                stderr=bowtie2_index_log_handler
            )
            bowtie2_index_log_handler.close()
            
            if bowtie2_code != 0:
                logging.info(f'Error while creating the indexed files for the reference genomes, more information in {log_dir}/general_log.txt')
            else:
                print('Reference index created successfully.')
                logging.info('Reference index created successfully.')
    except Exception as e:
        print(f'Error  while indexing the reference: {e}. Exiting the pipeline (more info at {log_dir}/general_log.txt).')
        exit(1)
    
    
    # --- PRINCIPAL LOOP ---
    print('--> Step 2: Processing each sample...')
    for sample in samples:
        sample_input_dir = os.path.join(input_directory, sample)

        # Sample separator for the logs handlers and general log (let the user know from which sample the logs are coming from)
        separator = f"\n{'='*40} PROCESSING SAMPLE: {sample}{'='*40}\n"
        fastp_log_handler.write(separator)
        bowtie2_log_handler.write(separator)
        samtools_log_handler.write(separator)
        
        logging.info(f'{separator}')

        # Check if the sample directory exists
        if not os.path.exists(sample_input_dir):
            logging.info(f'Sample directory {sample_input_dir} does not exist. Skipping sample {sample}.')
            continue
        
        # Defining paths for the raw reads (find_reads function searches for uncompressed or compressed fastq files)
        read_1 = utils.find_reads(sample_input_dir, f'{sample}_1.fastq')
        read_2 = utils.find_reads(sample_input_dir, f'{sample}_2.fastq')
        
        # Defining paths for the clean reads (adding .gz will make fastp output compressed files)
        sample_clean_dir = os.path.join(clean_reads_dir, sample)
        read_1_clean = os.path.join(clean_reads_dir, sample, f'{sample}_1_clean.fastq.gz')
        read_2_clean = os.path.join(clean_reads_dir, sample, f'{sample}_2_clean.fastq.gz')
        
        # Defining paths for the mapping output
        mapping_sample_dir = os.path.join(mapping_dir, sample)
        output_sam = os.path.join(mapping_sample_dir, f'{sample}.sam')
        output_bam = os.path.join(mapping_sample_dir, f'{sample}.bam')
        sorted_bam = os.path.join(mapping_sample_dir, f'{sample}_sorted.bam')
             
        # --- PIPELINE STEPS ---
        try:
            # Fastp cleaning of the raw reads
            if os.path.exists(read_1_clean) and os.path.exists(read_2_clean):
                logging.info(f'Cleaned reads for sample {sample} already exist. Skipping cleaning step.')
            else:
                logging.info(f'Cleaning reads for sample: {sample}...')
                os.makedirs(sample_clean_dir, exist_ok=True)
                fastp_code = utils.clean_reads(
                    read_1,
                    read_2,
                    read_1_clean,
                    read_2_clean,
                    threads,
                    min_quality=arguments.min_qual,
                    stdout=fastp_log_handler,
                    stderr=fastp_log_handler
                )
                
                if fastp_code != 0:
                    raise Exception('Fastp cleaning failed') # Genera el error del except del bucle, de manera que se salta el resto de pasos para este sample y continua con la siguiente muestra
                    logging.info(f'Error using fastp for sample {sample}, more information in {log_dir} at fastp_log.txt')
                else:
                    logging.info(f'Reads cleaned for sample {sample}')

            # Mapping the clean reads to the reference obelisk sequences
            os.makedirs(mapping_sample_dir, exist_ok=True)
            indexed_reference_path = str(os.path.join(reference_dir, 'indexed_reference', 'obelisk_ref'))
            if os.path.exists(output_sam):
                logging.info(f'Mapping file for sample {sample} already exists. Skipping mapping step.')
            else:
                
                logging.info(f'Mapping reads for sample: {sample}...')
                bowtie2_code = utils.map_reads(
                    read_1_clean, 
                    read_2_clean,
                    output_sam,
                    threads,
                    index_path,
                    stdout=bowtie2_log_handler,
                    stderr=bowtie2_log_handler
                )
                       
                if bowtie2_code != 0:
                    raise Exception('Bowtie2 mapping failed') # Genera el error del except del bucle, de manera que se salta el resto de pasos para este sample y continua con la siguiente muestra
                    logging.info(f'Error using bowtie2 for the sample {sample}, more information in {log_dir} at bowtie2_log.txt')
                else:
                    logging.info(f'Reads mapped for sample {sample}')
            
            # Indexing the Sam file generated from the mapping
            if os.path.exists(sorted_bam) and os.path.exists(f'{sorted_bam}.bai'):
                logging.info(f'BAM file and index for sample {sample} already exist. Skipping indexing step.')
            else:
                logging.info(f'Indexing the BAM file for sample: {sample}...')
                samtools_code = utils.index_bam(
                    output_sam,
                    output_bam,
                    sorted_bam,
                    stdout=samtools_log_handler,
                    stderr=samtools_log_handler
                )
                
                if samtools_code != 0:
                    logging.info(f'Error with samtools for the sample {sample}, more information in {log_dir}')
                    exit(1)
                else:
                    logging.info(f'Samtools was succesful for sample {sample}, continuing with the next sample.\n')
        except Exception as e:
            print(f'An unexpected error occurred while processing sample {sample}: {e}. Skipping this sample (more info at {log_dir}/general_log.txt).')
            continue
    # Closing the log handlers
    print('\nClosing log files...')
    fastp_log_handler.close()
    bowtie2_log_handler.close()
    samtools_log_handler.close()
    print('-- Pipeline finished --')
    logging.info('-- Pipeline finished --')
    # general_log.close() Hay que revisar esto para que toda la salida estándar de todo el pipeline se almacene este este archivo, así no sale nada por la terminal, 
    # y queda todo bien organizado. Con los logs de cada programa en su sitio, y el log general del pipeline por otro. 

if __name__ == '__main__':
    main()
    
      



