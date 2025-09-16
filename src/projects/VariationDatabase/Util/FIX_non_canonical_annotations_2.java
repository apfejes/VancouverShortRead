package src.projects.VariationDatabase.Util;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Utilities;
import src.lib.Error_handling.CommandLineProcessingException;

import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;


/**
 * Second script for fixing non_canonical annotations
 * @author afejes
 * @version $Revision: 3428 $
 */
public class FIX_non_canonical_annotations_2 {

	private FIX_non_canonical_annotations_2() {}
	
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
		LB.notice("db_name");
		LB.die();
	}
	

	
	
	
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Fix - Non canonical observations 2", "$Revision: 3428 $");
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
		
		String q1 = "select b.*, a.chromosome, a.position, a.canonical, a.observed " +
				"from snp as a, annotation as b " +
				"where a.snp_id = b.snp_id and observed not in ('A','C','T','G')";
		
		String q3 = "select count(*) from snp where chromosome = ? and position = ? and observed = ?";
		PreparedStatement s3 = psqlu.ps_create(q3);
		
		String q4 = "select snp_id from snp where chromosome = ? and position = ? and observed = ?";
		PreparedStatement s4 = psqlu.ps_create(q4);
		
		String q7 = "delete from annotation where annotation_id = ?";
		PreparedStatement s7 = psqlu.ps_create(q7);
		
		String q8 = "delete from snp where snp_id = ?";
		PreparedStatement s8 = psqlu.ps_create(q8);
		
		int deleted_snps = 0;
		int deleted_anno = 0;
		int inserted = 0;
		int count = 0;
		
		ResultSet rs1 = psqlu.select_statement(q1);
		while (PSQLutils.do_next(rs1)) {	
			count+=1;
			int old_anno_id = PSQLutils.get_field_Integer(rs1, "annotation_id");		//retrieve all fields of query
			int old_snp_id = PSQLutils.get_field_Integer(rs1, "snp_id");
			boolean strand = PSQLutils.get_field_Boolean(rs1, "strand");
			String notes = PSQLutils.get_field_String(rs1, "notes");
			int xlat_id = PSQLutils.get_field_Integer(rs1, "xlat_id");
			String chromosome = PSQLutils.get_field_String(rs1, "chromosome");
			int position = PSQLutils.get_field_Integer(rs1, "position");
			char canonical = PSQLutils.get_field_String(rs1, "canonical").charAt(0);
			char compl_obs = PSQLutils.get_field_String(rs1, "observed").charAt(0);
		
			char[] obs_set = Utilities.non_canonical_expansion(compl_obs);			//break the multiple observed into unique bases
				//get fields of interest
						
			String I1 = "INSERT INTO snp (chromosome, position, canonical, observed) VALUES ";
			boolean run_insert = false;
			for (char o : obs_set) {									//process each possible char in the non canonical set
				PSQLutils.ps_set_param(s3, 1, chromosome);
				PSQLutils.ps_set_param(s3, 2, position);
				PSQLutils.ps_set_param(s3, 3, o);
				int rows = PSQLutils.ps_get_count(s3);						//get count of snps that match this obs.
				if (rows == 0) {										//if there are no snps, create it.
					if (run_insert) {
						I1 = I1.concat(", ");
					} 
					I1 = I1.concat("('" + chromosome + "', " + position + "', '" + canonical + "', '" + o + "')");
					run_insert = true;
				}
			}	
			if (run_insert) {
				inserted = psqlu.run_SQL(I1);
			}
			
			String I2 = "INSERT INTO annotation (snp_id, strand, xlat_id, notes) VALUES ";
			boolean run_i2 = false;
			for (char o : obs_set) {									//process each possible char in the non canonical set
				PSQLutils.ps_set_param(s4, 1, chromosome);
				PSQLutils.ps_set_param(s4, 2, position);
				PSQLutils.ps_set_param(s4, 3, o);
				ResultSet rs4 = PSQLutils.ps_get_resultset(s4);
				PSQLutils.do_next(rs4);
				int new_snp_id = PSQLutils.get_field_Integer(rs4, "snp_id");
				/*insert new annotation for snp_id*/
				if (run_i2) {
					I2 = I2.concat(", ");
				}
				I2 = I2.concat("(" + new_snp_id + ", " + strand + "," + xlat_id + ", '" + notes + "')");
				run_i2 = true;
			}

			if (run_i2) {
				inserted += psqlu.run_SQL(I2);
			}
			
			PSQLutils.ps_set_param(s7, 1, old_anno_id);							//delete the old annotation to the first snp
			deleted_anno += PSQLutils.ps_executeUpdate(s7);
			
			
			PSQLutils.ps_set_param(s8, 1, old_snp_id);							//delete the snp
			deleted_snps += PSQLutils.ps_executeUpdate(s8);
		}
	
		PSQLutils.ps_close(s3);
		PSQLutils.ps_close(s4);
		PSQLutils.ps_close(s7);
		PSQLutils.ps_close(s8);


		LB.notice("Total rows processed :" + count );
		LB.notice("Rows deleted : " + deleted_anno);
		LB.notice("Rows deleted : " + deleted_snps);
		LB.notice("new snps inserted :" + inserted);
		psqlu.close();
		LB.close();
	}

}
