package src.projects.Transcript_DB.libs;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.Transcript_DB.objects.Junction;
import src.projects.VariationDatabase.libs.CommentFile;


/**
 * Import junctions script
 * @author VSRAP
 * @version $Revision: 3280 $
 */
// ESCA-JAVA0100:  ignore too many functions
public class ImportJunctions {
		
		 /*input variables*/
		private static String input_file;
		private static String output_path;
		private static String psql_file;
		private static String aligner;
		private static String aligner_ver;
		private static String name;
		private static String format;
		private static String platform;
		private static String keyword_file;
		private static String input_species;
		
		/*run statistics*/		
		private ImportJunctions() {}
		private static Log_Buffer LB = null;

		
		/**
		 * Processing command line arguments for program.
		 * 
		 * @param Variables
		 *            Command line arguments: input path, output path, Species,
		 *            Chromosome(s), min indel percent, min indel observed.
		 */
		private static void parseInput(HashMap<String, String> Variables) {
			if (Variables == null) {
				usage();
			}
			assert (Variables != null);

			if (Variables.containsKey("help")) {
				usage();
			}

			/* Do bootstrap calls here */
			if (Variables.containsKey("name")) {		
				CommandLine.test_parameter_count(LB, "name", Variables.get("name"), 1);
				name =Variables.get("name");
			} else {
				LB.notice("file names must be supplied with -name flag");
				usage();
			}	
				
			if (Variables.containsKey("output")) {		
				CommandLine.test_parameter_count(LB, "output", Variables.get("output"), 1);
				output_path = Variables.get("output");
				if (!output_path.endsWith(System.getProperty("file.separator"))) {
					output_path = output_path.concat(System.getProperty("file.separator"));
				}
				LB.notice("Log File: " + output_path + name  + ".log");
				LB.addLogFile(output_path + name  + ".log");
			} else {
				LB.error("An output directory must be supplied with the -output flag" );
				usage();
			}	
			
			/* end bootstrap  - print out results of bootstrapped variables*/ 
			LB.notice(" * Output file name  : " + output_path);		
			LB.notice(" * Name              : " + name);
					
			if (Variables.containsKey("format")) {		
				CommandLine.test_parameter_count_min(LB, "format", Variables.get("format"), 1);
				format= Variables.get("format");
				LB.notice(" * Input format      : " + format);
			} else {
				LB.error("indel file format must be supplied with -format flag");
				usage();
			}
			
			
			if (Variables.containsKey("aligner")) {		
				CommandLine.test_parameter_count_min(LB, "aligner", Variables.get("aligner"), 1);
				aligner = Variables.get("aligner");
				LB.notice(" * Input aligner     : " + aligner);
			} else {
				LB.error("aligner must be supplied with -aligner flag");
				usage();
			}
			
			
			if (Variables.containsKey("aligner_ver")) {		
				CommandLine.test_parameter_count_min(LB, "aligner_ver", Variables.get("aligner_ver"), 1);
				aligner_ver = Variables.get("aligner_ver");
				LB.notice(" * aligner version   : " + aligner_ver);
			} else {
				LB.error("aligner version must be supplied with -aligner_ver flag");
				usage();
			}
			
			if (Variables.containsKey("psql")) {
				CommandLine.test_parameter_count(LB, "psql", Variables.get("psql"), 1);
				psql_file = Variables.get("psql");
				LB.notice(" * PSQL config file  : " + psql_file);
			} else {
				LB.error("Must specify psql config file with the -psql flag");
				usage();
			}
				
			if (Variables.containsKey("platform")) {
				CommandLine.test_parameter_count(LB, "platform", Variables.get("platform"), 1);
				platform = Variables.get("platform");
				LB.notice(" * Platform          : " + platform);
			} else {
				LB.error("Must specify platform used with -platform flag: Illumina, SOLID, 454");
				usage();
			}
			
			if (Variables.containsKey("input_species")) {
				CommandLine.test_parameter_count(LB, "input_species", Variables.get("input_species"), 1);
				input_species = Variables.get("input_species");
				LB.notice(" * Reference          : " + input_species);
			} else {
				LB.error("Must specify reference with -input_species flag: hg18, hg19");
				usage();
			}
			
			
			if (Variables.containsKey("input_file")) {
				CommandLine.test_parameter_count(LB, "input_file", Variables.get("input_file"), 1);
				input_file = Variables.get("input_file");
				LB.notice(" * Input file        : " + input_file);
				if (Variables.containsKey("input")) {
					LB.warning("Ignoring -input flag.  Redundant with -input_file flag.");
				}
			} else { 
				LB.error("An input file must be supplied with the -input_file flag" );
				usage();
			}

			if (Variables.containsKey("keyword_file")) {
				CommandLine.test_parameter_count(LB, "keyword_file", Variables.get("keyword_file"), 1);
				keyword_file = Variables.get("keyword_file");
				LB.notice(" * Keyword File      : " + keyword_file);
			} else {
				keyword_file = "";
				LB.notice(" * Keyword File      : none");
			}
			
			
			/*remove standard ht entries. Then process whatever is left with a warning:*/

			Variables.remove("input_file");
			Variables.remove("output");
			Variables.remove("format");
			Variables.remove("psql");
			Variables.remove("name");
			Variables.remove("aligner");
			Variables.remove("aligner_ver");
			Variables.remove("platform");
			Variables.remove("keyword_file");
			Variables.remove("input_species");
			

			Iterator<String> keys = Variables.keySet().iterator();
			if (keys.hasNext()) {
				LB.error("Could not process the following flags:");
				for (String k : new IterableIterator<String>(keys)) {
					LB.error("  * " + k);
				}
				LB.die();
			}
		}

		private static void usage() {
			LB.notice("This program requires the following parameters:");
			LB.notice(" -input_file    | <String> | provide the full path to the aligned file.");
			LB.notice(" -output        | <String> | provide a valid path for the output.");
			LB.notice(" -input_species | <String> | provide a valid path for the output.");
			LB.notice(" -reference     | <String> | provide reference name.");
			LB.notice(" -format        | <String> | The format of the indel file to read.");
			LB.notice(" -aligner       | <String> | Name of the aligner that provided the reads.");
			LB.notice(" -aligner_ver   | <String> | Version of the aligner that provided the reads .");
			LB.notice(" -name          | <String> | Provides an identifier at the start of each file name.");
			LB.notice(" -platform      | <String> | Illumina, 454 or SOLiD required");
			LB.notice(" -psql          | <String> | The location of the psql configuration file to use.");
			LB.notice(" -keyword_file  | <String> | provide the full path to a file containing keywords for the library ");
			LB.die();
		}

		
		/**
		 * Main function for processing Transcriptome data.
		 * 
		 * @param args
		 */
		public static void main(String[] args) {

			LB=Log_Buffer.getLogBufferInstance();
			// ESCA-JAVA0266:
			LB.addPrintStream(System.out);
			Thread th = new Thread(LB);
			th.start();
			HashMap<String, String> Variables = null;
			try {
				 Variables = CommandLine.process_CLI(args);
			} catch (CommandLineProcessingException CLPE) {
				LB.error(CLPE.getMessage());
				LB.die();
			}
			parseInput(Variables);									//interprets command line args.
			
			new CurrentVersion(LB);
			LB.Version("Import Junctions", "$Revision: 3280 $");
			
			String keywords = "";
			if (!"".equals(keyword_file)) {
				CommentFile cf = new CommentFile(LB, keyword_file);
				keywords = cf.readfile();
				cf.close();
			}
			
			// Assigning the rest of the parameters with dummy values for now. 
			// In the future these parameters must be read from command line.
			int read_length = -1;
			int read_length_alt = -1;
			boolean cancer = false;
			String file_location = " ";
			String contact = " ";
			String protocol = " ";
			String reference = " ";
			boolean cell_line = false; 

			PsqlJunctionInsert psqlji = new PsqlJunctionInsert (LB, psql_file);
			GenericJunctionIterator gji = new GenericJunctionIterator(LB, format, input_file);
			
			ArrayList<Junction> VJunction = new ArrayList<Junction>();
			int count = 0;
			int batch = 0;
			Junction j = null;
			LB.notice("Processing");
			while ((j = gji.next()) != null) {
				VJunction.add(j);
				count += 1;
				if (count % 5000000 == 0) {
					psqlji.insertJunctions(VJunction,
							input_species,
							aligner, 
							aligner_ver, 
							name,
							reference,
							read_length,
							read_length_alt,
							cancer,
							file_location,
							contact,
							protocol,
							cell_line,
							platform,
							keywords);
					VJunction.clear();
					batch += 1;
					LB.notice("Batch " + batch + " of junctions inserted.");
				}
			}
			LB.notice("Inserting remaining (" + VJunction.size() + ") Junctions to DB");
			psqlji.insertJunctions(VJunction,
					input_species,
					aligner, 
					aligner_ver, 
					name,
					reference,
					read_length,
					read_length_alt,
					cancer,
					file_location,
					contact,
					protocol,
					cell_line,
					platform,
					keywords);
			psqlji.close();
			LB.close();
		}
}
