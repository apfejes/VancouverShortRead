package src.projects.VariationDatabase.Util;

import java.sql.ResultSet;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.Util.Threads.FixCanonicalBaseThreaded;
import src.projects.VariationDatabase.libs.PSQLutils;

/**
 * Script for fixing canonical base names, and compressing snp entries to remove duplicates.
 * @author afejes
 * @version $Revision: 2928 $
 */
public class FIX_Update_Canonical_Base_Names {

	private FIX_Update_Canonical_Base_Names() {}
	
	private static String psql_file;
	private static String db_name;
	private static String old_base;
	private static String new_base;
	
	private static int THREADS = -1;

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
		

		if (Variables.containsKey("from")) {
			CommandLine.test_parameter_count(LB, "from", Variables.get("from"), 1);
			old_base = Variables.get("from");
			LB.notice(" * Old Base          : " + old_base);
		} else {
			LB.error("Must specify the name of the base to change with the -from flag");
			usage();
		}

		if (Variables.containsKey("to")) {
			CommandLine.test_parameter_count(LB, "to", Variables.get("to"), 1);
			new_base = Variables.get("to");
			LB.notice(" * New Base          : " + new_base);
		} else {
			LB.error("Must specify the new name of the base to change to with the -to flag");
			usage();
		}
		
		if (Variables.containsKey("threads")) {
			CommandLine.test_parameter_count(LB, "threads", Variables.get("threads"), 1);
			THREADS = Integer.valueOf(Variables.get("threads"));
			LB.notice(" * No. of Threads    : " + THREADS);
		} else {
			LB.error("Must specify the number of threads to use with the -threads flag");
			usage();
		}

		
		
		Variables.remove("psql");
		Variables.remove("db_name");
		Variables.remove("from");
		Variables.remove("to");
		Variables.remove("threads");
		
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
		LB.notice("-from");
		LB.notice("-to");
		LB.notice("-threads");
		LB.die();
	}
	
	
	private static boolean isDone(FixCanonicalBaseThreaded[] mtt) {
		for (int i = 0; i < THREADS; i++) {
			if (mtt[i].has_ids()) {
				return false;
			}
		}
		return true;
	}
	
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version(" Fix - Update Canonical Base Names", "$Revision: 2928 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		LB.notice(" * Converting        : " + old_base + " to " + new_base);

		
		LB.notice("Main string now retrieving list of snp_ids that need to be modified....");
		PSQLutils psql = new PSQLutils(LB, psql_file, db_name);
		String Query1 = "select snp_id from snp where canonical = '" + old_base + "'";
		ResultSet rs1 = psql.select_statement(Query1);
		LB.notice("Completed!");
		
		
		LB.notice("Spawning " + THREADS + " Threads...");
		FixCanonicalBaseThreaded[] mtt = new FixCanonicalBaseThreaded[THREADS];
		Thread[] mth = new Thread[THREADS];
		for (int t = 0; t < THREADS; t++) {
			mtt[t] = new FixCanonicalBaseThreaded(LB, psql_file, db_name, t, old_base, new_base);
			mth[t] = new Thread(mtt[t]);
			mth[t].start();
		}
		LB.notice("Completed!");
		
		int count = 0;
		int i = 0;
		while (PSQLutils.do_next(rs1)) {
			count +=1;
			int snp_id = PSQLutils.get_field_Integer(rs1, 1);
			while (mtt[i].pending() > 50000) {
				i+=1; 
				if ( i >= THREADS ) { i = 0; }
				try {
					// ESCA-JAVA0087: sleep is valid when waiting for other threads.
					Thread.sleep(100);
				} catch (InterruptedException ie) {
					LB.debug("Something went wrong in sleep");
				}	
			}
			mtt[i].new_id(snp_id);
			i+=1; if ( i >= THREADS ) { i = 0; }
		}	

		PSQLutils.close_resultset(rs1);
		
		LB.notice("All snp_ids passed on to threads... waiting");
		while (!isDone(mtt)) {
			try {
				// ESCA-JAVA0087: sleep is valid when waiting for other threads.
				Thread.sleep(3000);
			} catch (InterruptedException ie) {
				LB.debug("Something went wrong in sleep");
			}
		}	
		
		LB.notice("Waiting complete... moving on, starting by closing all threads.");
		for (int t = 0; t < THREADS; t++) {
			mtt[t].close();
		}		
		
		psql.close();
		LB.close();
	}

}
