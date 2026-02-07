##########################################################################
# Utilities code for mapping metagenome proyects against a obelisk reference
##########################################################################
#
#
# La idea es que el programa reciba la carpeta en la que se encuentran los archivos de las lecturas crudas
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
#       - Los archivos necesarios para ver los mapeos se podrían extraer en otra carpeta 05_results. Dentro
#         de esta carpeta estarían los archivos necesarios para visualizar el mapeo (_sorted.bam .bam.bai
#         y la referencia de los obeliscos)
#
#       - Habría que buscar si hay alguna otra forma en la que se pueda visualizar el mapeo, inlcuso ver 
#         si existe alguna forma de generar reportes en html con el mapeo. 
#########################################################################

# Importando los móculos necesarios
import os # Este paquete nos permite manejar las rutas de archivos en python
import subprocess # Este paquete se utiliza para ejecutar comandos en la terminal desde Python
import sys # Este paquete se puede utilizar para manejar la salida estándar y los errores de los programas
import glob # Este paquete se utiliza para buscar archivos que coincidan con un patrón específico

#### PATTERN RECOGNITION FUNCTION
def find_reads (input_dir, pattern):
    '''
    Esta función busca los archivos de lecturas en la carpeta de entrada del proyecto.
    Utiliza el módulo glob para buscar archivos que coincidan con el patrón especificado.
    Devuelve una lista de rutas completas a los archivos encontrados.
    '''
    # Busca tanto .fastq como .fastq.gz
    files = glob.glob(os.path.join(input_dir, f"{pattern}*"))
    return files[0] if files else None

#### FASTP CLEANING FUNCTION
def clean_reads (read_1, read_2, read_1_clean, read_2_clean, threads, min_quality=30, stdout=sys.stdout, stderr=sys.stderr):
    '''
    Esta función recoge lecturas del proyecto que se quiere analizar y las limpia usando el programa fastp.
    Las lecturas limpias se guardan en el directorio 02_clean_reads que se ha definido en main.py.
    Lo más importante de esta función es cómo identifica estas lecturas, para evitar problemas a la hora 
    de identificar estas lecturas.
    '''
    # Comando para ejecutar fastp
    comando_trim = (
        f'fastp -i {read_1} -I {read_2} -o {read_1_clean} -O {read_2_clean}'
        f' --average_qual {min_quality} --n_base_limit 0 --cut_front --cut_tail --thread {threads}'
    )
    return subprocess.call(comando_trim, shell=True, stdout=stdout, stderr=stderr)


#### BOWTIE2 INDEX BUILDING FUNCTION
def build_bowtie2_index (ref_path, index_prefix, threads, stdout=sys.stdout, stderr=sys.stderr):
    '''
    Esta función crea el índice de la referencia de obeliscos utilizando el programa bowtie2-build.
    El índice se guarda en la carpeta 04_reference/index, esta acción se realiza en main.py
    '''
    # Comando para ejecutar bowtie2-build
    comando_index = f'bowtie2-build  {ref_path} {index_prefix} -p {threads}'
    return subprocess.call(comando_index, shell=True, stdout=stdout, stderr=stderr)
    
#### BOWTIE2 MAPPING FUNCTION
def map_reads (read_1_clean, read_2_clean, output_sam, threads, index_path, stdout=sys.stdout, stderr=sys.stderr):
    '''
    Esta función mapea las lecturas limpias contra la referencia de obeliscos utilizando el programa 
    bowtie2. El archivo de salida .bam se guarda en la carpeta 03_mapping que se ha definido en main.py.
    '''
    # Comando para ejecutar bowtie2 y samtools
    # El comando de bowtie2 necesita que se le pase el prefijo del índice de la referencia, esto genera un problema a la hora
    # de llamarlo en la función main, ya que debe tener la ruta completa junto con el prefijo del índice. 
    comando_map = (
        f'bowtie2 -x {index_path} -1 {read_1_clean} -2 {read_2_clean} -S {output_sam} -p {threads}'
    )
    return subprocess.call(comando_map, shell=True, stdout=stdout, stderr=stderr)

#### SAMTOOLS INDEXING FUNCTION FROM SAM TO BAM.BAI
def index_bam (output_sam, output_bam, sorted_bam, stdout=sys.stdout, stderr=sys.stderr):
    '''
    Esta función crea el índice del archivo .sam  utilizando el programa samtools.
    El archivo de índice se guarda en la misma carpeta que el archivo .bam ordenado.
    Los comandos de samtools se van realizando de manera secuencial, comprabando que cada uno de ellos se realiza correctamente.
    '''
    # Convertir SAM a BAM
    comando_view = f'samtools view -b {output_sam} -o {output_bam}'
    exit_code = subprocess.call(comando_view, shell=True, stdout=stdout, stderr=stderr)
    if exit_code != 0:
        print('Error while transforming from SAM to BAM format.')
        return exit_code
    
    # Ordenar el BAM
    comando_sort = f'samtools sort {output_bam} -o {sorted_bam}'
    exit_code = subprocess.call(comando_sort, shell=True, stdout=stdout, stderr=stderr)
    if exit_code != 0:
        print('Error while sorting the BAM file')
        return exit_code
    
    # Indexar el BAM
    comando_index = f'samtools index {sorted_bam}'
    return subprocess.call(comando_index, shell=True, stdout=stdout, stderr=stderr)

    
##########################################################################   



    

