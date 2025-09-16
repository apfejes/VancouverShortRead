package src.projects.VariationDatabase.libs;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.sql.ResultSet;
import src.lib.ioInterfaces.Log_Buffer;


/**
 * Unfinished code for MatchedPair data in the Variation Database.
 * @author afejes
 * @version $Revision: 2965 $
 */
public class MatchedPair {

	private MatchedPair () {}
	
	
	// ESCA-JAVA0138:
	/**
	 * 
	 * @param LB
	 * @param psql
	 * @param library1
	 * @param library2
	 * @param min_obs
	 * @param min_percent
	 * @return 			an int[3] array, with:
	 *  						value[0] corresponding to lib1 (total snps)
	 *  						value[1] corresponding to overlap snps from both libraries
	 *  						value[2] corresponding to lib2 (total snps)
	 *  	 * 
	 */
	public static int[] get_overlaps(Log_Buffer LB,
			PSQLutils psql, String library1, String library2, int min_obs, float min_percent) {
		
		
		String Query1 = "select count(*) from library where name='" + library1 + "'";
		ResultSet rs1 = psql.select_statement(Query1);
		PSQLutils.do_next(rs1);
		int rows1 = PSQLutils.get_field_Integer(rs1, 1);
		PSQLutils.close_resultset(rs1);
		
		String Query2 = "select count(*) from library where name='" + library2 + "'";
		ResultSet rs2 = psql.select_statement(Query2);
		PSQLutils.do_next(rs2);
		int rows2 = PSQLutils.get_field_Integer(rs2, 1);
		PSQLutils.close_resultset(rs2);
		
		
		String Query3 = "select * from library where name ='" + library1 + "'";
		ResultSet rs3 = psql.select_statement(Query3);
		
		String Query4 = "select * from library where name ='" + library2 + "'";
		ResultSet rs4 = psql.select_statement(Query4);
		
		int lib_id1 = 0;
		int lib_id2 = 0;
		
		if (rows1 > 1 ) {
			LB.notice("The library name provided has more than one record:");
			while (PSQLutils.do_next(rs3)) {
				lib_id1 = PSQLutils.get_field_Integer(rs3, "library_id");
				String name = PSQLutils.get_field_String(rs3, "name");
				int platform_id = PSQLutils.get_field_Integer(rs3, "platform_id");
				String sub_q_1 = "select name from platform where platform_id = " + platform_id;
				ResultSet sqrs1 = psql.select_statement(sub_q_1);
				PSQLutils.do_next(sqrs1);
				String platform = PSQLutils.get_field_String(sqrs1, "name");
				PSQLutils.close_resultset(sqrs1);
				LB.notice("\t" + lib_id1 + "\t" + name + "\t" + platform);
			}	
			LB.query("Please select the library id (first column) that matches the dataset you would like to query.");
			// open up standard input
			BufferedReader br = new BufferedReader(new InputStreamReader(System.in));

			LB.query("Enter the name of the library you wish to update : ");
			try {
				lib_id1 = Integer.valueOf(br.readLine());
				br.close();
			} catch (IOException ioe) {
				LB.error("IO error trying to read library name!");
				LB.die();
			}							
		} else {
			if (PSQLutils.do_next(rs3)) {
				lib_id1 = PSQLutils.get_field_Integer(rs3, "library_id");
				PSQLutils.close_resultset(rs3);
			} else {
				LB.error("No library with name " + library1 + " found");
				LB.error("Halting.");
				LB.die();
			}
		}
		
		if (rows2 > 1 ) {
			LB.notice("The library name provided has more than one record:");
			while (PSQLutils.do_next(rs4)) {
				lib_id2 = PSQLutils.get_field_Integer(rs4, "library_id");
				String name = PSQLutils.get_field_String(rs4, "name");
				int platform_id = PSQLutils.get_field_Integer(rs4, "platform_id");
				String sub_q_1 = "select name from platform where platform_id = " + platform_id;
				ResultSet sqrs1 = psql.select_statement(sub_q_1);
				PSQLutils.do_next(sqrs1);
				String platform = PSQLutils.get_field_String(sqrs1, "name");
				PSQLutils.close_resultset(sqrs1);
				LB.notice("\t" + lib_id2 + "\t" + name + "\t" + platform);
			}	
			LB.query("Please select the library id (first column) that matches the dataset you would like to query.");
			// open up standard input
			BufferedReader br = new BufferedReader(new InputStreamReader(System.in));

			LB.query("Enter the name of the library you wish to update : ");
			try {
				lib_id2 = Integer.valueOf(br.readLine());
				br.close();
			} catch (IOException ioe) {
				LB.error("IO error trying to read library name!");
				LB.die();
			}							
		} else {
			if (PSQLutils.do_next(rs4)) {
				lib_id2 = PSQLutils.get_field_Integer(rs4, "library_id");
				PSQLutils.close_resultset(rs4);	
			} else {
				LB.error("No library with name " + library2 + " found");
				LB.error("Halting.");
				LB.die();
			}
			
		}
		
		
		
		//get dataset
		String Q1_a = "select count(*) from (select distinct a.snp_id from observations as a " +
				"where a.library_id = " + lib_id1;
		String Q1_b = "select count(*) from (select distinct a.snp_id from observations as a " +
				"where a.library_id = " + lib_id2;
		//get overlap between data sets.
		String Q2_a = "select count(*) from (select distinct a.snp_id from observations as a, observations as b " +
				"where a.snp_id = b.snp_id " +
				"and a.library_id = " + lib_id1 + " and b.library_id = " + lib_id2;
		
		//first set
		if (min_obs > 1) {
			Q1_a = Q1_a.concat(" and a.variation_obs >= " + min_obs);
			Q1_b = Q1_b.concat(" and a.variation_obs >= " + min_obs);
			Q2_a = Q2_a.concat(" and a.variation_obs >= " + min_obs + " and b.variation_obs >= " + min_obs);
		}
		if (min_percent > 0) {
			Q1_a = Q1_a.concat(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent);
			Q1_b = Q1_b.concat(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent);
			Q2_a = Q2_a.concat(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent 
					+ " and b.variation_obs/cast(b.coverage as float) >= " + min_percent);
		}	

		Q1_a = Q1_a.concat(") as z");
		Q1_b = Q1_b.concat(") as z");
		Q2_a = Q2_a.concat(") as z");
		
		
		int[] values = new int[3];
		
		ResultSet rsq1 = psql.select_statement(Q1_a);
		PSQLutils.do_next(rsq1);
		values[0] = PSQLutils.get_field_Integer(rsq1, 1);
		PSQLutils.close_resultset(rsq1);

		rsq1 = psql.select_statement(Q1_b);
		PSQLutils.do_next(rsq1);
		values[2] = PSQLutils.get_field_Integer(rsq1, 1);
		PSQLutils.close_resultset(rsq1);
		
		rsq1 = psql.select_statement(Q2_a);
		PSQLutils.do_next(rsq1);
		values[1] = PSQLutils.get_field_Integer(rsq1, 1);
		PSQLutils.close_resultset(rsq1);
		
		return values;
	}
}
