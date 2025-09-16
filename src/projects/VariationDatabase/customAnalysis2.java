package src.projects.VariationDatabase;

import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Iterator;

import src.lib.CommandLine;
import src.lib.CurrentVersion;
import src.lib.IterableIterator;
import src.lib.Error_handling.CommandLineProcessingException;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;

import src.projects.VariationDatabase.libs.PSQLutils;


/**
 * A script for performing a custom analysis - not for general use.
 * @author afejes
 * @version $Revision: 3428 $
 */

public class customAnalysis2 {

	
	private customAnalysis2() {}
	
	private static String psql_file;
	private static String db_name;
	private static String output_path;
	
	private static int MIN_COVG = 5;
	private static float MIN_SNP_RATIO = 0.25f;
	
	
	private static Log_Buffer LB = null;

	private static HashMap<String, ArrayList<String>> results;
	
	
	private static void parse_input(HashMap<String, String> Variables) {
		if (Variables == null) {
			usage();
		}
		assert (Variables != null);

		if (Variables.containsKey("help")) {
			usage();
		}
			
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
		
		if (Variables.containsKey("output")) {		
			CommandLine.test_parameter_count(LB, "output", Variables.get("output"), 1);
			output_path = Variables.get("output");
			if (!output_path.endsWith(System.getProperty("file.separator"))) {
				output_path = output_path.concat(System.getProperty("file.separator"));
			}
		} else {
			LB.error("An output directory must be supplied with the -output flag" );
			usage();
		}	
		LB.notice(" * Output directory  : " + output_path);
		
		Variables.remove("psql");
		Variables.remove("db_name");
		Variables.remove("output");
		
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
		LB.notice("-conf");
		LB.notice("-psql");
		LB.notice("-db_name");
		LB.notice("-output");
		
		LB.die();
	}

	
	
	
	/**
	 * @param args
	 */
	public static void main(String[] args) {
		LB=Log_Buffer.getLogBufferInstance();
		// ESCA-JAVA0266:
		LB.addPrintStream(System.out);
		Thread th = new Thread(LB);
		th.start();
		new CurrentVersion(LB);
		LB.Version("Custom Analysis 2", "$Revision: 3428 $");
		HashMap<String, String> Variables = null;
		try {
			 Variables = CommandLine.process_CLI(args);
		} catch (CommandLineProcessingException CLPE) {
			LB.error(CLPE.getMessage());
			LB.die();
		}
		
		parse_input(Variables);									//interprets command line args.
		assert(Variables != null);
		
		results = new HashMap<String,ArrayList<String>>();
		PSQLutils psql = new PSQLutils(LB, psql_file, db_name);
		//get library ids
		
		//String[] names = new String[5];
		String[] names = {"HS0299", "HS0419", "HS0428", "HS0445", "HS0477"};
		
		String[] lib = new String[5];
		HashMap<Integer, Integer> snps_done = new HashMap<Integer, Integer>(); 
		
		
		for (int x =0; x < names.length; x++) {
			String Query1 = "select * from library where name ='" + names[x] + "'";
			//LB.debug(Query1);
			ResultSet rs = psql.select_statement(Query1);
			PSQLutils.do_next(rs);
			lib[x] = PSQLutils.get_field_String(rs, "library_id");
			PSQLutils.close_resultset(rs);
			//grow queries:
			String Query2 = "select snp_id, coverage, variation_obs from observations where library_id='" + lib[x] + "'" +
					" and coverage > " + MIN_COVG + 
					" and (variation_obs/coverage) > " + MIN_SNP_RATIO;
			//LB.debug(Query2);
			ResultSet r2 = psql.select_statement(Query2);
			
			//feed results into an ArrayList
			ArrayList<Integer> snp_ids = new ArrayList<Integer>();
			while (PSQLutils.do_next(r2)) {
				snp_ids.add(PSQLutils.get_field_Integer(r2, "snp_id"));
			}
			PSQLutils.close_resultset(r2);
			//for each SNP, figure out what other data sets share it
			Iterator<Integer> i = snp_ids.iterator();
			IterableIterator<Integer> it_i = new IterableIterator<Integer>(i);
			for (Integer l : it_i) {
				if (snps_done.containsKey(l)) {
					continue;
				} else {
					snps_done.put(l, 0);
					String Query3 = "select count(*) from observations where snp_id='" + l + "'";
					//LB.debug(Query3);
					ResultSet rs3 = psql.select_statement(Query3);
					int rows = 0;
					PSQLutils.do_next(rs3);
					rows = PSQLutils.get_field_Integer(rs3, 1);
					PSQLutils.close_resultset(rs3);
					
					LB.debug("Observations including identical snps: " + rows);
					ArrayList<String> libs = new ArrayList<String>();
					String Query3b = "select count(*) from (select snp_id, chromosome, position from snp where snp_id = '" 
						+ l + "') as a, snp as b where a.chromosome = b.chromosome " +
						"and a.position = b.position and a.snp_id != b.snp_id"; 					
					//LB.debug(Query3b);
					ResultSet rs3b = psql.select_statement(Query3b);
					PSQLutils.do_next(rs3b);
					rows += PSQLutils.get_field_Integer(rs3b,1);
					PSQLutils.close_resultset(rs3b);
					LB.debug("Observations including different SNPs:  " + rows);
					// ESCA-JAVA0049:
					if (rows != 0) {
						String Query4a = "select chromosome, position from snp where snp_id = '" + l + "'";
						//LB.debug(Query4a);
						ResultSet rs4a = psql.select_statement(Query4a);
						PSQLutils.do_next(rs4a);
						String chromosome = PSQLutils.get_field_String(rs4a, "chromosome");
						String position = PSQLutils.get_field_String(rs4a, "position");
						PSQLutils.close_resultset(rs4a);
						
						String Query4b = "select snp_id from snp where chromosome = '"  + chromosome +
								"' and position = '" + position + "'";
						//LB.debug(Query4b);
						ResultSet rs4b = psql.select_statement(Query4b);
						ArrayList<Integer> snp_list = new ArrayList<Integer>();
						
						while (PSQLutils.do_next(rs4b)) {
							int temp_id = PSQLutils.get_field_Integer(rs4b, "snp_id");
							snp_list.add(temp_id);
						}

						Integer[] snp_array = snp_list.toArray(new Integer[snp_list.size()]);
						
						Arrays.sort(snp_array);
						String snp_key = null;
						for (int t : snp_array) {
							if (snp_key != null) {
								snp_key = snp_key.concat("-" + t);
							} else {
								snp_key = String.valueOf(t);
							}
						}
						for (int s_id : snp_list) {
							String Query4c = "select b.name from observations as a, library as b where " +
								"a.library_id = b.library_id " + "and a.snp_id ='" + s_id + "'";
							//LB.debug(Query4c); 
							ResultSet rs4c = psql.select_statement(Query4c);
							while (PSQLutils.do_next(rs4c)) {
								libs.add(PSQLutils.get_field_String(rs4c, 1));
							}
							PSQLutils.close_resultset(rs4c);
						}

						//search for other names in the dataset. (names[0-4])
						String[] lib_a = libs.toArray(new String[libs.size()]);
						String key = names[x];
						boolean skip = false;
						for (int u = 0; u < x; u++) {
							if (Arrays.binarySearch(lib_a, names[u]) >= 0 ) {// found
								skip = true;  //already processed this
								LB.debug("skipping record - found in "  + names [u]);
							} //don't care if not found.
						}
						
						if (!skip) {
							for (int u =x+1; u < names.length; u++) {
								if (Arrays.binarySearch(lib_a, names[u]) >= 0 ) {// found
									key = key.concat("-" + names[u]);
								} //don't care if not found.
							}
							LB.debug("key = " + key);
							
							if (!results.containsKey(key)) {
								results.put(key, new ArrayList<String>());
							}
							results.get(key).add(snp_key);
						}	
					} else {
						if (!results.containsKey(names[x])) {		//unique to this data set.
							results.put(names[x], new ArrayList<String>());
							LB.debug("Adding to " + names[x]);
						}
						ArrayList<String> t = results.get(names[x]);
						t.add(String.valueOf(l));
					}
				} 
			}
		}
		
		
		Iterator<String> res = results.keySet().iterator();
		IterableIterator<String> i_res = new IterableIterator<String>(res);
		int count = 0;
		for (String s: i_res) {
			FileOut fo = new FileOut(LB, output_path + s + ".txt", false);
			fo.writeln("SNP IDs for " + s);
			LB.debug("Dumping snp_ids for " + s + "\t" + count + " of " + results.size());
			ArrayList<String> t = results.get(s);
			fo.writeln("#Total number of snps (by position) in dataset : " + t.size());
			String header = " ";
			for (String snp_concat : t ) {
				int t_c =0;
				int t_nc =0;
				int t_c_var_obs = 0;
				int t_nc_var_obs = 0;
				String[] snp_ids = snp_concat.split("-");
				for (String id : snp_ids) {
					String QueryOut = "select chromosome, position, canonical, observed from snp where snp_id='" + id + "'";
					//LB.debug(QueryOut);
					ResultSet rsOa = psql.select_statement(QueryOut);
					PSQLutils.do_next(rsOa);
					
					String temp_header = PSQLutils.get_field_String(rsOa, "chromosome") + "-" + 
							PSQLutils.get_field_String(rsOa, "position"); 
					
					if (header.equals(temp_header)) { 
						fo.writeln(PSQLutils.get_field_String(rsOa, "canonical") + "->" +
								PSQLutils.get_field_String(rsOa, "observed"));	
					} else {
						fo.writeln("snp: " + id + "\t" + 
								PSQLutils.get_field_String(rsOa, "chromosome") + "\t" + 
								PSQLutils.get_field_String(rsOa, "position"));
						
						fo.writeln(PSQLutils.get_field_String(rsOa, "canonical") + "->" +
								PSQLutils.get_field_String(rsOa, "observed"));
						header = temp_header;
					
					}
					PSQLutils.close_resultset(rsOa);

					String QueryOut2 = "select b.name, b.cancer, c.aligner, c.snp_caller, a.coverage, " +
							"a.variation_obs, a.quality, a.comment " +
							"from observations as a, library as b, aligner_param as c " +
							"where a.snp_id='" + id + "' and a.library_id = b.library_id and a.aligner_id = c.aligner_id " +
							"order by b.cancer, b.name";
					//LB.debug(QueryOut2);
					ResultSet rsOb = psql.select_statement(QueryOut2);
					
					int c = 0;
					int nc = 0;
					boolean cancer = false;
					while (PSQLutils.do_next(rsOb)) {
						cancer = PSQLutils.get_field_Boolean(rsOb, "cancer");
						if (cancer) {
							c += 1;
							t_c += 1;
							t_c_var_obs += 1;
						} else {
							nc += 1;
							t_nc += 1;
							t_nc_var_obs += 1;
						}
						fo.writeln("\t" +  
							PSQLutils.get_field_String(rsOb, "name") + "\t" + 
							cancer + "\t" +
							PSQLutils.get_field_String(rsOb, "aligner") + "\t" + 
							PSQLutils.get_field_String(rsOb, "snp_caller") + "\t" + 
							PSQLutils.get_field_String(rsOb, "coverage") + "\t" +
							PSQLutils.get_field_String(rsOb, "variation_obs") + "\t" +
							PSQLutils.get_field_String(rsOb, "quality") + "\t" +
							PSQLutils.get_field_String(rsOb, "comment"));						
					}
					PSQLutils.close_resultset(rsOb);

					String QueryOut3 = "select a.notes, b.field_name from annotation as a, annotation_XLAT as b " +
					"where a.snp_id='" + id + "' and a.xlat_id = b.xlat_id" ;
					//LB.debug(QueryOut3);
					ResultSet rsOc = psql.select_statement(QueryOut3);
					while (PSQLutils.do_next(rsOc)) {
						fo.writeln("\tRef:\t" +
								PSQLutils.get_field_String(rsOc, "field_name") + "\t" + 
								PSQLutils.get_field_String(rsOc, "notes"));
					}
					PSQLutils.close_resultset(rsOc);
					
					fo.writeln("\tSummary:\tcancer: " +
							c + "\tnon_cancer: " +
							nc + "\t" + (float)c/(float)nc);
				}
				fo.writeln("  Set: " + snp_concat + "\t" +
							t_c + "\t" + t_c_var_obs + "\t" +
							t_nc + "\t" + t_c_var_obs + "\t" + 
							(float)t_c/(float)t_nc);
			}
			count++;
			fo.close();
		}
		psql.close();
		LB.close();
	}

}
