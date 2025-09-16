package src.projects.VariationDatabase.Util;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLroutines;
import src.projects.VariationDatabase.libs.PSQLutils;

/** Partial script for importing library details from LIMS or text export from LIMS.
 * 
 * @author afejes
 * @version $Revision: 3403 $
 */

public class Migrate_Library_Details_2 {
	
	private Migrate_Library_Details_2() {}
	
	private static String psql_file;
	private static String db_name;
	private static Log_Buffer LB = null;
	
	private static void parse_input(final HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

	
		if (Variables.containsKey("psql")) {
			CommandLine.test_parameter_count(LB, "psql", Variables.get("psql"), 1);
			psql_file = Variables.get("psql");
			LB.notice(" * PSQL conf file    : " + psql_file);
		} else {
			LB.error("Must specify psql connection configuration file with the -psql flag");
			usage();
		}

		if (Variables.containsKey("db_name")) {
			CommandLine.test_parameter_count(LB, "db_name", Variables.get("db_name"), 1);
			db_name = Variables.get("db_name");
			LB.notice(" * PSQL Database name: " + db_name);
		} else {
			LB.error("Must specify psql database name with the -db_name flag");
			usage();
		}
		
		Variables.remove("psql");
		Variables.remove("db_name");
		
		final Iterator<String> keys = Variables.keySet().iterator();
		if (keys.hasNext()) {
			LB.error("Could not process the following flags:");
			for (final String k : new IterableIterator<String>(keys)) {
				LB.error("  * " + k);
			}
			LB.die();
		}
	
	}
	
	
	private static void usage() {
		LB.notice("This program requires the following parameters:");
		LB.notice("-psql");
		LB.notice("-db_name");
		LB.die();
	}
	
	
	
	
	public static void main(final String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		//ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		final Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Migrate Library Details part 2", "$Revision: 3403 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (final CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);

		
		final PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		final PSQLroutines psqlr = new PSQLroutines(LB, psqlu);
		
		final HashMap<String, String[]> d = new HashMap<String, String[]>();
		

		final FileIn fi = new FileIn(LB, "/home/afejes/solexa1_export-2010-05-02.tsv", "\t", true);
		
		while (true) {
			final String[] line = fi.get_next();
			if (line == null) {
				break;
			} else {
				d.put(line[0], line);
			}
		}
		
		
		/**
		 *                                          
		 * 
		 * library_name						name			HS1914 
		 * src_desc 				[1]		comments(a)		Tumor genomic DNA (DNA390 and WGA461) from pt44 Lung Met. FNA (Liver) 
		 * 													pre (HS1914 - tumor content: 60%) and post treatment (HS1915 - tumor 
		 * 													content: 80%) was submitted for EXC-PET Library construction and 
		 * 													sequencing. 
		 * solexarun_type 			[3]		PET				Paired
		 * reference_text 			[4]		reference		NBL02
		 * read_length				[5]		read_length		51
		 * cellular_condition 		[7]			
		 * sequencing_run_comments	[9]		X				EXC-PET Library mrm set to Approved (2010-02-08);
		 * upper_protocol 			[10]	protocol(a)		Exon Capture
		 * lower_protocol			[11]	protocol(b)		SLX-PET
		 * 
		 * will overwrite protocol from part 1.
		 * 
		 */
		
		 /* library_id SERIAL PRIMARY KEY,  
		 * name text,						// the internal name of the library : MM0044 
		* reference text,			Y		// the internal ref of the library : SJ0095 
		* read_length integer,		Y		// the maximal read length for the library 
		* protocol text,			Y		// the type of protocol from which the sps were derived - eg genome, RNA-Seq 
		* PET boolean				Y		// True if PET 
		 */
		
		
		final String update_w_cellline = "UPDATE library SET reference = ?" +
				", read_length = ?" +
				", protocol = ?" +
				", PET = ?" + 
				", cell_line = True" +
				" where name = ?";
		final String update_w_organ = "UPDATE library SET reference = ?" +
				", read_length = ?" +
				", cancer_type = ?" +
				", protocol = ?" +
				", PET = ?" + 
				" where name = ?";
		
		final PreparedStatement ps_up_w_organ  = psqlu.ps_create(update_w_organ);
		final PreparedStatement ps_up_w_cl = psqlu.ps_create(update_w_cellline);
		
		final String q1 = "select distinct name from library";
		final ResultSet rs1 = psqlu.select_statement(q1);
		// ESCA-JAVA0076:  Ignore repeating numbers, related to field order.
		while (PSQLutils.do_next(rs1)) {					//
			int rows = 0;
			final String name = PSQLutils.get_field_String(rs1, "name");
			final String[] details = d.get(name);
			if (details == null) {
				LB.debug("can't retrieve details for " + name + ". Moving on to next");
				continue;
			}
			LB.debug("retieving for " + name);
			for (int x=0; x < details.length; x++) {
				LB.debug("details[" + x + "] = " + details[x]);
			}
			
			
			if (details[6].equalsIgnoreCase("cell line")) {
				PSQLutils.ps_set_param(ps_up_w_cl, 1, details[4]);						//ref
				PSQLutils.ps_set_param(ps_up_w_cl, 2, Integer.valueOf(details[5]));						//read len
				PSQLutils.ps_set_param(ps_up_w_cl, 3, details[10] + " " + details[11]);	//protocol
				if (details[3].equalsIgnoreCase("paired")) {						
					PSQLutils.ps_set_param(ps_up_w_cl, 4, true);						//PET
				} else if (details[3].equalsIgnoreCase("single")){
					PSQLutils.ps_set_param(ps_up_w_cl, 4, false);						//Not PET
				} else {
					PSQLutils.ps_set_param(ps_up_w_cl, 4, " ");
				}
				PSQLutils.ps_set_param(ps_up_w_cl, 5, name);
			
				
				rows = PSQLutils.ps_executeUpdate(ps_up_w_cl);
			} else {
				PSQLutils.ps_set_param(ps_up_w_organ, 1, details[4]);
				PSQLutils.ps_set_param(ps_up_w_organ, 2, Integer.valueOf(details[5]));
				PSQLutils.ps_set_param(ps_up_w_organ, 3, details[2]);
				PSQLutils.ps_set_param(ps_up_w_organ, 4, details[10] + " " +details[11]);
				if (details[3].equalsIgnoreCase("paired")) {						
					PSQLutils.ps_set_param(ps_up_w_organ, 5, true);						//PET
				} else if (details[3].equalsIgnoreCase("single")){
					PSQLutils.ps_set_param(ps_up_w_organ, 5, false);						//Not PET
				} else {
					PSQLutils.ps_set_param(ps_up_w_organ, 5, " ");
				}
				PSQLutils.ps_set_param(ps_up_w_organ, 6, name);
				
				rows = PSQLutils.ps_executeUpdate(ps_up_w_organ);
			}
			LB.notice(rows + " updated for library " + name);
		}
		
		
		PSQLutils.ps_close(ps_up_w_cl);
		PSQLutils.ps_close(ps_up_w_organ);
		
		psqlr.close();
		psqlu.close();
		LB.close();
		
	}
	
}
