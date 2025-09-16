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


/**
 * Unfinished code for migrating information into the variation database..
 * @author afejes
 * @version $Revision: 3403 $
 */
public class Migrate_Library_Details {

	private Migrate_Library_Details() {}
	
	private static String psql_file;
	private static String db_name;
	private static Log_Buffer LB = null;
	
	private static void parse_input(HashMap<String, String> Variables) {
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
		Variables.remove("simulate");
		Variables.remove("library");
		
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
		LB.notice("-psql");
		LB.notice("-db_name");
		LB.die();
	}
	
	
	
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		//ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Migrate Library Details part 2", "$Revision: 3403 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);

		
		PSQLutils psqlu = new PSQLutils(LB, psql_file, db_name);
		PSQLroutines psqlr = new PSQLroutines(LB, psqlu);
		
		HashMap<String, String[]> d = new HashMap<String, String[]>();
		

		FileIn fi = new FileIn(LB, "/home/afejes/solexa1_export2-2010-05-02.tsv", "\t", true);
		
		while (true) {
			String[] line = fi.get_next();
			if (line == null) {
				break;
			} else {
				d.put(line[0], line);
			}
		}
		
		
		
		String update_w_cellline = "UPDATE library SET reference = ?, protocol = ?, " +
				"cell_line = True where name = ?";
		String update_w_organ = "UPDATE library SET reference = ?, protocol = ? " +
				"? where name = ?";
		
		PreparedStatement ps_up_w_organ  = psqlu.ps_create(update_w_organ);
		PreparedStatement ps_up_w_cl = psqlu.ps_create(update_w_cellline);
		
		String q1 = "select distinct name from library";
		ResultSet rs1 = psqlu.select_statement(q1);
		while (PSQLutils.do_next(rs1)) {					//
			int rows = 0;
			String name = PSQLutils.get_field_String(rs1, "name");
			String[] details = d.get(name);
			if (details == null) {
				LB.debug("can't retrieve details for " + name + ". Moving on to next");
				continue;
			}
			LB.debug("retieving for " + name);
			for (int x=0; x < details.length; x++) {
				LB.debug("details[" + x + "] = " + details[x]);
			}
			
			
			if (details[2].equalsIgnoreCase("cell line")) {
				PSQLutils.ps_set_param(ps_up_w_cl, 1, details[1]);
				PSQLutils.ps_set_param(ps_up_w_cl, 2, details[4]);
				PSQLutils.ps_set_param(ps_up_w_cl, 3, name);
				LB.debug("runnning 'UPDATE library SET reference = " + details[1] 
				       + ", protocol = " + details[4]  
				       +" , cell_line = True where name = " + name + "'");
				rows = PSQLutils.ps_executeUpdate(ps_up_w_cl);
			} else {
				PSQLutils.ps_set_param(ps_up_w_organ, 1, details[1]);
				PSQLutils.ps_set_param(ps_up_w_organ, 2, details[4]);
				PSQLutils.ps_set_param(ps_up_w_organ, 3, name);
				LB.debug("UPDATE library SET reference = "+ details[1] 
						+", protocol = "+ details[4]
						+" where name = "+ name);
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
