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
import src.projects.VariationDatabase.libs.PSQLroutines;
import src.projects.VariationDatabase.libs.PSQLutils;


/**
 * This class was written fo help fix duplicate observations in the Variation Database.  
 * @author afejes
 * @version $Revision: 3403 $
 */
public class FIX_delete_duplicate_obs {

	private FIX_delete_duplicate_obs() {}
	
	private static String psql_file;
	private static String db_name;
	private static String[] library;
	private static boolean simulate;
	
	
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
		
		if (Variables.containsKey("simulate")) {
			CommandLine.test_parameter_count(LB, "simulate", Variables.get("simulate"), 0);
			simulate = true;
		} else {
			simulate = false;
		}
		LB.notice(" * Simulate Only : " + simulate);

		if (Variables.containsKey("library")) {
			library = Variables.get("library").split(",");
			if (library.length == 0) {
				LB.error("-library flag must be followed by a list of libraries from which snps are investigated");
				LB.die();
			}
		} else {
			LB.error("Must specify library name with the -library flag");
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
		LB.notice("-library");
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
		LB.Version("Fix - Delete Duplicate Observations", "$Revision: 3403 $");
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
		
		int[] library_ids = new int[library.length];
	
		for (int x = 0; x < library.length; x++) {
			library_ids[x] = psqlr.get_library_id_with_query(library[x]);
			LB.notice("Will process library id = " + library_ids[x]); 
		}
		
		
		String q1 = "select g.* from observations as g, " +
				"(select library_id, snp_id, coverage, canonical_obs, " +
				"variation_obs, quality, homozygous, aligner_id, pipeline_ver, count(*) " +
				"from observations " +
				"where library_id = ? " +
				"group by library_id, snp_id, coverage, canonical_obs, variation_obs, " +
				"quality, homozygous, aligner_id, pipeline_ver " +
				"having (count(*) > 1)) as h " +
				"where g.library_id = h.library_id and g.snp_id = h.snp_id " +
				"order by library_id, snp_id, coverage, canonical_obs, variation_obs, " +
				"quality, homozygous, aligner_id, pipeline_ver";
		PreparedStatement s1 = psqlu.ps_create(q1);
		
		String q2 = "delete from observations where obs_id = ?";
		PreparedStatement s2 = psqlu.ps_create(q2);
		
		int deleted_obs = 0;
		int simulated_del = 0; 
 
		int l_library_id = 0;
		int l_snp_id = 0;
		int l_coverage = 0; 
		int l_canonical_obs = 0;
		int l_variation_obs = 0;
		String l_quality = "";
		int l_homozygous = 0;
		int l_aligner_id = 0;
		int l_pipeline_ver = 0;

		
		
		for (int l : library_ids) {
			PSQLutils.ps_set_param(s1, 1, l);
			ResultSet rs1 = PSQLutils.ps_get_resultset(s1);
			while (PSQLutils.do_next(rs1)) {			
				
				int obs_id = PSQLutils.get_field_Integer(rs1, "obs_id"); 
				int library_id = PSQLutils.get_field_Integer(rs1, "library_id");
				int snp_id = PSQLutils.get_field_Integer(rs1, "snp_id");
				int coverage = PSQLutils.get_field_Integer(rs1, "coverage"); 
				int canonical_obs = PSQLutils.get_field_Integer(rs1, "canonical_obs");
				int variation_obs = PSQLutils.get_field_Integer(rs1, "variation_obs");
				String quality = String.valueOf(PSQLutils.get_field_Double(rs1, "quality"));
				int homozygous = PSQLutils.get_field_Integer(rs1, "homozygous");
				int aligner_id = PSQLutils.get_field_Integer(rs1, "aligner_id");
				int pipeline_ver = PSQLutils.get_field_Integer(rs1, "pipeline_ver");
				
				if (	library_id == l_library_id &&  
						snp_id == l_snp_id  &&
						coverage == l_coverage   &&
						canonical_obs == l_canonical_obs && 
						variation_obs == l_variation_obs &&  
						quality.equals(l_quality) && 
						homozygous == l_homozygous && 
						aligner_id == l_aligner_id && 
						pipeline_ver == l_pipeline_ver  
					) {
					
					/*LB.notice("deleting " + obs_id + "\t" +
							snp_id + "\t" + 
							coverage + "\t" + 
							canonical_obs + "\t" + 
							variation_obs + "\t" +
							quality + "\t" +
							homozygous + "\t" +
							aligner_id + "\t" +
							pipeline_ver);
					*/
					//delete obs_id
					if (!simulate) {
						PSQLutils.ps_set_param(s2, 1, obs_id);
						deleted_obs += PSQLutils.ps_executeUpdate(s2);
					} else {
						simulated_del += 1;
					}
					
					
				} else {										
					/*LB.notice("keeping: " + obs_id + "\t" +
							snp_id + "\t" + 
							coverage + "\t" + 
							canonical_obs + "\t" + 
							variation_obs + "\t" +
							quality + "\t" +
							homozygous + "\t" +
							aligner_id + "\t" +
							pipeline_ver);
					*/ 
					l_library_id = library_id;
					l_snp_id = snp_id;
					l_coverage = coverage; 
					l_canonical_obs = canonical_obs;
					l_variation_obs = variation_obs;
					l_quality = quality;
					l_homozygous = homozygous;
					l_aligner_id = aligner_id;
					l_pipeline_ver = pipeline_ver;
				}
			
			}
		}
				
		PSQLutils.ps_close(s1);
		PSQLutils.ps_close(s2);

		LB.notice("Total rows deletions simulated  :" + simulated_del);
		LB.notice("Total rows actually deleted     :" + deleted_obs );
		psqlr.close();
		psqlu.close();
		LB.close();
	}

}
