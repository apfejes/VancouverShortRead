package src.projects.VariationDatabase.Util;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;

import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;

/**
 * Fix non canonical annotations in the Variations Database. All annotations in
 * the database must be canonical
 * 
 * @author afejes
 * @version $Revision: 3403 $
 * 
 */
public class FIX_non_canonical_annotations {

	private FIX_non_canonical_annotations() {}
	
	private static String psql_file;
	private static String db_name;

	private static char[][] dataset = {{'R','G','A'}, {'R','A','G'}, {'Y','T','C'},	{'Y','C','T'}, {'W','T','A'}, 
		{'W','A','T'}, {'S','G','C'}, {'S','C','G'}, {'M','C','A'}, {'M','A','C'}, {'K','T','G'}, {'K','G','T'}};

	
	
	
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
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Fix - Non canonical observations", "$Revision: 3403 $");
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
		
		String Q1 = "select b.snp_id as old_id, c.snp_id as new_id from snp as a, snp as c, " +
				"annotation as b where a.observed =  ?  and a.canonical = ? " +
				"and a.snp_id = b.snp_id and a.chromosome = c.chromosome " +
				"and a.position = c.position and c.observed = ?";	
		PreparedStatement ps1 = psqlu.ps_create(Q1);

		String Q2 = "update observations set snp_id = ? where snp_id = ?";
		PreparedStatement ps2 = psqlu.ps_create(Q2);

		String Q3 = "update annotation set snp_id = ? where snp_id = ?";
		PreparedStatement ps3 = psqlu.ps_create(Q3);
		
		String Q4 = "delete from snp where snp_id = ?";
		PreparedStatement ps4 = psqlu.ps_create(Q4);
		
		int count = 0;
		int deleted = 0;

		// ESCA-JAVA0270:
		for (int i = 0; i < dataset.length; i++ ) {
			for (int x = 0; x < 3; x++) {
				PSQLutils.ps_set_param(ps1, x+1, String.valueOf(dataset[i][x] ));
			}
			LB.notice(" * Converting        : " + dataset[i][0] + "/" + dataset[i][1] + " to " + dataset[i][2]);			
			ResultSet rs1 = PSQLutils.ps_get_resultset(ps1);
			while (PSQLutils.do_next(rs1)) {
				count ++;
				int old_id = PSQLutils.get_field_Integer(rs1, "old_id");
				int new_id = PSQLutils.get_field_Integer(rs1, "new_id");
		
				PSQLutils.ps_set_param(ps2, 1, new_id);
				PSQLutils.ps_set_param(ps2, 2, old_id);
				PSQLutils.ps_executeUpdate(ps2);

				PSQLutils.ps_set_param(ps3, 1, new_id);
				PSQLutils.ps_set_param(ps3, 2, old_id);
				PSQLutils.ps_executeUpdate(ps3);

				PSQLutils.ps_set_param(ps4, 1, old_id);
				deleted += PSQLutils.ps_executeUpdate(ps4);
				if (count % 10000 == 0 ) {
					LB.notice("count = " + count);
				}
				
//					LB.notice("Updated snp_id = " + new_id + " from snp_id = " + old_id);
			}		
			PSQLutils.close_resultset(rs1);
			
			PSQLutils.ps_close(ps1);
			PSQLutils.ps_close(ps2);
			PSQLutils.ps_close(ps3);
			PSQLutils.ps_close(ps4);		
		} 
		
		LB.notice("Rows deleted = " + deleted);
		
		psqlu.close();
		LB.close();
	}

}
