package src.projects.VariationDatabase.libs;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;

import java.util.Set;

import org.ensembl.datamodel.Exon;
import org.ensembl.datamodel.Gene;
import org.ensembl.datamodel.Location;
import org.ensembl.datamodel.Sequence;
import org.ensembl.datamodel.Transcript;
import org.ensembl.datamodel.Translation;
import org.ensembl.util.SequenceUtil;

import src.lib.Ensembl;
import src.lib.Utilities;
import src.lib.Graphics.RGBcolour;
import src.lib.analysisTools.SNP_Analysis;
import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;
import src.lib.objects.Triplet;
import src.lib.objects.Tuple;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.EnsemblMaps;
import src.projects.VariationDatabase.objects.SNPAnnotationRecord;
import src.projects.VariationDatabase.objects.SNPDBRecord;
import src.projects.VariationDatabase.objects.SNPObsDBRecord;
import src.projects.VariationDatabase.objects.SNPObsRecord;
import src.projects.VariationDatabase.objects.SNPRecord;
import src.projects.VariationDatabase.objects.SNP_TYPE;
import src.projects.VariationDatabase.objects.TreeNode;

// ESCA-JAVA0136: ignore too many method warning.
// ESCA-JAVA0100:
/**
 * SNPs in Region is the core functionality of the SNP database api. You can
 * query pretty much anything with this library given a set of coordinates of
 * interest.
 * @author afejes
 * @version $Revision: 3692 $
 * 
 */
public class SNPsInRegion {
	
	

	private static Log_Buffer LB = null;
	private static PSQLutils psqlu = null;
	private static PSQLSampleInfo psqlsi = null;
	private static String psql_file = null;
	private static boolean sampleDB = false;
	private static final int BATCH_SIZE = 1000000;
	// ESCA-JAVA0076:  really, it's not a magic number if it's a defined constant. 
	private static int PRINT_FREQ = 1000;
	private static int PERCENT = 100;
	
	private static boolean init_cnc_count = false;
	private static float cancer_lib_count = -1;
	private static float normal_lib_count = -1;

	private static PreparedStatement ps_annotation = null;
	private static PreparedStatement ps_get_snp = null;
	private static PreparedStatement ps_get_normal = null;
	private static PreparedStatement ps_get_library = null;
	private static PreparedStatement get_snp_ids_ps_q1 = null;
	private static PreparedStatement get_snps_ps_q1 = null;
	private static PreparedStatement get_snps_ps_byID = null;
	private static PreparedStatement get_snps_ps_chr = null;
	private static PreparedStatement get_snps_ps_q2 = null;
	private static PreparedStatement getCancerNormalCount = null;
	private static PreparedStatement getVarTotalCount = null;
	private static PreparedStatement getSnvDescription = null;
	private static PreparedStatement getObsCovForLib = null;
	private static PreparedStatement getLibIdsWithSNV = null;
	
	private static HashMap<Integer, String> libraryInfo = null;
	private static HashMap<Integer, Boolean> libraryCancerInfo = null;
	private static HashMap<Integer, String> AlignerInfo = null;
	private HashMap<String, RGBcolour> colours = null;
	
	private static final String libraryTable = "library";
	private static PreparedStatement get_snps_ps_q3 = null;
	private static PreparedStatement getCancerCountByObs = null;
	private static PreparedStatement getNormalCountByObs = null;
	private static PreparedStatement getSNPIDbyPos = null;
	private static PreparedStatement PSinDBSNPbySNPid = null;
	private static String curDBSNPver = "";
	private static PreparedStatement get_snps_by_lib_name_ps;
	private static PreparedStatement psGetDBSNPIdBySNPId = null;
	private static PreparedStatement PSisRNAeditBySNPid = null;
	private static PreparedStatement PSgetLibraryIdBySNPid = null;
	private static PreparedStatement psGetLibraryWithSNPid = null;
	private static final int MIN_LIBS_TO_USE_IN_OPT = 50;
	
	public SNPsInRegion(Log_Buffer logbuffer, PSQLutils psqlutils, Ensembl ens, String psqlfile, boolean extDB) {
		LB = logbuffer;	
		LB.Version("SNPs In Region Library", "$Revision: 3692 $");
		psqlu = psqlutils;
		sampleDB = extDB;
		psql_file = psqlfile;
		if (ens == null) {
			LB.error("ensembl object must be initialized before using SNPsInRegion.");
			LB.die();
		}
	}

	public void close() {
		if (ps_annotation != null) {
			PSQLutils.ps_close(ps_annotation);
			ps_annotation = null;
		}
		if (ps_get_snp != null) {
			PSQLutils.ps_close(ps_get_snp);
			ps_get_snp = null;
		}
		if (ps_get_normal != null) {
			PSQLutils.ps_close(ps_get_normal);
			ps_get_normal = null;
		}
		if (ps_get_library != null) {
			PSQLutils.ps_close(ps_get_library);
			ps_get_library = null;
		}
		if (get_snp_ids_ps_q1 != null) {
			PSQLutils.ps_close(get_snp_ids_ps_q1);
			get_snp_ids_ps_q1 = null;
		}
		if (get_snps_ps_q1 != null) {
			PSQLutils.ps_close(get_snps_ps_q1);
			get_snps_ps_q1 = null;
		}
		if (get_snps_ps_chr != null) {
			PSQLutils.ps_close(get_snps_ps_chr);
			get_snps_ps_chr = null;
		}
		if (get_snps_ps_q2 != null) {
			PSQLutils.ps_close(get_snps_ps_q2);
			get_snps_ps_q2 = null;
		}
		if (get_snps_ps_byID != null) {
			PSQLutils.ps_close(get_snps_ps_byID);
			get_snps_ps_byID = null;
		}
		if (getCancerNormalCount != null) {
			PSQLutils.ps_close(getCancerNormalCount);
			getCancerNormalCount = null;
		}
		if (getSnvDescription != null) {
			PSQLutils.ps_close(getSnvDescription);
			getSnvDescription = null;
		}
		if (getObsCovForLib != null) {
			PSQLutils.ps_close(getObsCovForLib);
			getObsCovForLib = null;
		}
		if (getVarTotalCount != null) {
			PSQLutils.ps_close(getVarTotalCount);
			getVarTotalCount = null;
		}
		if (getLibIdsWithSNV != null) {
			PSQLutils.ps_close(getLibIdsWithSNV);
			getLibIdsWithSNV = null;
		}
		if (libraryInfo != null) {
			libraryInfo.clear();
			libraryInfo = null;
			libraryCancerInfo.clear();
			libraryCancerInfo = null;
		}
		if (AlignerInfo != null) {
			AlignerInfo.clear();
			AlignerInfo = null;
		}
		
		if (psqlsi != null){
			psqlsi.close();
			psqlsi = null;
		}

		psqlu.close();
		
		psqlu.close();

	}
	
	
	
	private static void create_annotations_ps(){ 
		String ps = "select a.notes, b.field_name, b.description from annotation as a, annotation_XLAT as b " +
			"where a.snp_id= ? and a.xlat_id = b.xlat_id" ;
		ps_annotation = psqlu.ps_create(ps);
	}
	
		
	
	private static void create_get_snps_ps_q1(){ 
		String Query1 = "select * from snp where chromosome = ? and position between ? and ?";
		get_snps_ps_q1 = psqlu.ps_create(Query1);
	}

	private static void create_get_snps_by_id() { 
		String query = "select snp_id, chromosome, position, observed, canonical from " +
				"snp where snp_id = ?";
		get_snps_ps_byID = psqlu.ps_create(query);
	}
	
	
	private static void createObsCovForLib() { 
		String query = "select variation_obs, coverage, aligner_id, homozygous " +
				"from observations where snp_id =? and library_id = ?";
		getObsCovForLib = psqlu.ps_create(query);
	}
	
	private static void createGetVarTotalCount() {
		String query = "select variation_obs, coverage from observations where snp_id = ? and library_id = ?";
		getVarTotalCount = psqlu.ps_create(query);
	}
	
	private static void createGetCancerNormalCount() {
		String query = "select l.cancer, count(l.cancer) from observations as o, library as l " +
				"where o.snp_id = ? and l.library_id = o.library_id group by cancer";
		getCancerNormalCount = psqlu.ps_create(query);
	}

	private static void createGetLibIdsWithSNV() {
		String query = "select library_id from observations where snp_id = ?";
		getLibIdsWithSNV= psqlu.ps_create(query);
	}

	
	
	private static void createSnvDescriptionPS(int min_obs, int min_cov, float min_percent) {
		String q = "select a.variation_obs, a.coverage, a.library_id, a.aligner_id, a.homozygous "
				+ "from observations as a "
				+ "where a.snp_id = ?";
		if (min_obs > 1) {
			q = q.concat(" and a.variation_obs >= " + min_obs);
		}
		if (min_cov > 1) {
			q = q.concat(" and coverage >= " + min_cov);
		}
		if (min_percent > 0) {
			q = q.concat(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent); 		// min_percent
		}
		getSnvDescription = psqlu.ps_create(q);
	}	
	
	private static void createLibraryInfo() {

		if (psqlsi == null) {
			if (sampleDB) {
				psqlsi = new PSQLSampleInfo(LB, psql_file);		//this uses an external SampleDB 
			} else {
				psqlsi = new PSQLSampleInfo(LB, psqlu);				//this uses the VDB
			}
		}

		String q = "select library_id, name, cancer, cell_line, protocol, sample_id from library"; 
		ResultSet libs = psqlu.select_statement(q);
		libraryInfo = new HashMap<Integer, String>();
		libraryCancerInfo = new HashMap<Integer, Boolean>();


		//LB.debug("Running Create Library");
		while (PSQLutils.do_next(libs)) {
			Boolean cancer = PSQLutils.get_field_Boolean(libs, "cancer");
			int sample_id = PSQLutils.get_field_Integer(libs, "sample_id");
			String protocol = PSQLutils.get_field_String(libs, "protocol");
			int lib_id = PSQLutils.get_field_Integer(libs, "library_id");
			String data = 
				PSQLutils.get_field_String(libs, "name") + "\t" +
				(cancer ? "cancer" : "normal" ) + "\t" +
				(PSQLutils.get_field_Boolean(libs, "cell_line") ? "cell_line" : "tissue") + "\t" + 
				(protocol.equalsIgnoreCase("") ? "unknown" : protocol) + "\t" +
				psqlsi.get(sample_id);
				
				
			libraryInfo.put(lib_id, data);
			libraryCancerInfo.put(lib_id, cancer);
		}
		PSQLutils.close_resultset(libs);
	}



	private static void createAlignerInfo() { 
		String q = "select aligner_id, aligner, aligner_ver, snp_caller , snp_caller_ver from aligner_param"; 
		ResultSet libs = psqlu.select_statement(q);
		AlignerInfo = new HashMap<Integer, String>();
		while (PSQLutils.do_next(libs)) {
			String data = 
				PSQLutils.get_field_String(libs, "aligner") + "-" +
				PSQLutils.get_field_String(libs, "aligner_ver") + "\t" +
				PSQLutils.get_field_String(libs, "snp_caller") + "-" +
				PSQLutils.get_field_String(libs, "snp_caller_ver");
			AlignerInfo.put(PSQLutils.get_field_Integer(libs, "aligner_id"), data);
		}
		PSQLutils.close_resultset(libs);
	}
	
	private static void create_get_snps_ps_chr(int[] library_ids, boolean drop_negative_quality){
		StringBuffer Query1 = new StringBuffer();
		Query1.append("select a.* from snp as a, observations as b " +
				"where a.chromosome = ? and library_id in (" 
				+ library_ids[0]);
		for (int x = 1; x < library_ids.length; x++) {
			Query1.append(", " + library_ids[x]);
		}
		Query1.append(") ");
		if (drop_negative_quality) {
			Query1.append("and quality >= 0 ");
		}	
		Query1.append(" and a.snp_id = b.snp_id");
		get_snps_ps_chr = psqlu.ps_create(Query1.toString());
	}
	
	private static void create_get_snps_ps_q1(int[] library_ids, boolean drop_negative_quality){ 
		StringBuffer Query1 = new StringBuffer();
		Query1.append("select a.* from snp as a, " +
				"observations as b where a.chromosome = ? and library_id in (" 
				+ library_ids[0]);
		for (int x = 1; x < library_ids.length; x++) {
			Query1.append(", " + library_ids[x]);
		}
		Query1.append(") ");
		if (drop_negative_quality) {
			Query1.append("and quality >= 0 ");
		}	
		Query1.append(" and a.snp_id = b.snp_id and a.position between ? and ? ");
		get_snps_ps_q1 = psqlu.ps_create(Query1.toString());
	}
	
	
	private static void create_get_snps_ps_q2(int min_obs, float min_percent) { 
		String q2 = "select a.variation_obs, a.coverage, b.name, b.cancer, b.cell_line " +
		"from observations as a, library as b " +
		"where a.snp_id = ? and a.library_id = b.library_id";		//snp_id
		if (min_obs > 1) {
			q2 = q2.concat(" and a.variation_obs >= " + min_obs ); //min_obs
		}
		if (min_percent > 0) {
			q2 = q2.concat(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent); 		// min_percent
		}
		get_snps_ps_q2 = psqlu.ps_create(q2);
	}

	
	//*********************************** end of create functions *******************************/
		
	
	
	public static Tuple<Integer, Integer> getCancerNormalCount(int snp_id) { 
	
		if (getCancerNormalCount == null) {
			createGetCancerNormalCount();
		}
		
		PSQLutils.ps_set_param(getCancerNormalCount, 1, snp_id );
		ResultSet rs1 = PSQLutils.ps_get_resultset(getCancerNormalCount);
		int cancer = 0; 
		int normal = 0;

		
		while (PSQLutils.do_next(rs1)) {
			boolean row_cancer = PSQLutils.get_field_Boolean(rs1, "cancer");
			int row_count = PSQLutils.get_field_Integer(rs1, "count");
			if (row_cancer) {
				cancer = row_count;
			} else {
				normal = row_count;
			}
		}
				
		return new Tuple<Integer, Integer>(cancer, normal);
		
	}
	
	
	private static ArrayList<SNPRecord> convertToSNPRecordArray(ResultSet rs1) { 
		HashSet<Integer> uniq_snp = new HashSet<Integer>();
		ArrayList<SNPRecord> snps = new ArrayList<SNPRecord>();
		
		while (PSQLutils.do_next(rs1)) {
			int snp_id = PSQLutils.get_field_Integer(rs1, "snp_id");
			if (!uniq_snp.contains(snp_id)) {
				SNPRecord t = new SNPRecord(
						PSQLutils.get_field_String(rs1, "chromosome"),
						PSQLutils.get_field_Integer(rs1, "position"),
						PSQLutils.get_field_String(rs1, "observed").charAt(0),
						PSQLutils.get_field_String(rs1, "canonical").charAt(0),
						snp_id);
				uniq_snp.add(snp_id);
				snps.add(t);
			} 	
		}
		uniq_snp.clear();
		return snps;
	}
	
	
	// ESCA-JAVA0138:
	public void get_snps_by_chromosome(int[] library_ids, String chromosome,
			int min_obs, int min_cov, float min_percent, float max_normal_ratio, float percent_diff, 
			boolean drop_negative_quality, EnsemblMaps map, FileOut full,
			FileOut summary, HTMLOut html) {
	
		//LB.debug("Getting snps by chromosome - make PS");
		if (get_snps_ps_chr == null) {
			if (library_ids == null) {
				LB.error ("Can not use this funcionality - looking for snps by chromosome without specifying library id.");
			} else {
				create_get_snps_ps_chr(library_ids, drop_negative_quality);
			}
		}
		PSQLutils.ps_set_param(get_snps_ps_chr, 1, chromosome );
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_snps_ps_chr);

		ArrayList<SNPRecord> snps = convertToSNPRecordArray(rs1);
		PSQLutils.close_resultset(rs1);

		process_snp_resultset_summary(snps, library_ids, map, min_obs, min_cov,
				min_percent, max_normal_ratio, percent_diff, full, summary, html);
	}
	
	
	// ESCA-JAVA0138:
	public void get_snps(int[] library_ids, String chromosome,
			int start, int end, int min_obs, int min_cov, float min_percent,
			float max_normal_ratio, float percent_diff, boolean drop_negative_quality,
			EnsemblMaps map, FileOut full, FileOut summary, HTMLOut html) {

		if (get_snps_ps_q1 == null) {
			if (library_ids == null) {
				create_get_snps_ps_q1();
			} else {
				create_get_snps_ps_q1(library_ids, drop_negative_quality);
			}	
		}
		
		PSQLutils.ps_set_param(get_snps_ps_q1, 1, chromosome );
		PSQLutils.ps_set_param(get_snps_ps_q1, 2, start );
		PSQLutils.ps_set_param(get_snps_ps_q1, 3, end );
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_snps_ps_q1);
		
		if (get_snps_ps_q2 == null) {
			create_get_snps_ps_q2(min_obs, min_percent);
		}
		
		ArrayList<SNPRecord> snps = convertToSNPRecordArray(rs1);		
		process_snp_resultset_summary(snps, library_ids, map, min_obs, min_cov,
				min_percent, max_normal_ratio, percent_diff, full, summary,
				html);
		
		PSQLutils.close_resultset(rs1);	
	}
	
	
	
	public static String[] getObsDetails(int snp_id, int library_id) {
		if (getObsCovForLib == null) {
			createObsCovForLib();
		}
		
		if (AlignerInfo== null) {
			createAlignerInfo();
		}
		
		PSQLutils.ps_set_param(getObsCovForLib, 1, snp_id);
		PSQLutils.ps_set_param(getObsCovForLib, 2, library_id);
		ResultSet rs3 = PSQLutils.ps_get_resultset(getObsCovForLib);
		ArrayList<String> result = new ArrayList<String>();
		while (PSQLutils.do_next(rs3)) {
			int var_obs = PSQLutils.get_field_Integer(rs3, "variation_obs");
			int coverage = PSQLutils.get_field_Integer(rs3, "coverage");
			int homozygous = PSQLutils.get_field_Integer(rs3, "homozygous");
		    int alignerId = PSQLutils.get_field_Integer(rs3, "aligner_id");
		    String s = (var_obs + "/" + coverage + "\t" + 
		    		((homozygous == 1) ? "heterozygous" : ((homozygous == 0)? "homozygous" :"uncalled") ) 
					+ "\t" +
					AlignerInfo.get(alignerId));
		    result.add(s);
		}
		return result.toArray(new String[result.size()]);
	}
	
	
	
	// ESCA-JAVA0138:
	/**
	 * Method for processing result sets to provide both summary and full
	 * reports.
	 * 
	 * @param snps 				list of snps to provide the summary for.
	 * @param map EnsemblMaps 	object
	 * @param max_normal_ratio
	 * @param min_obs
	 * @param min_cov  			minimum total coverage
	 * @param min_percent   	minimum percent fraction of variant /total coverage
	 * @param library_ids
	 * @param percent_diff  	difference in population between cancers and normals.
	 * @param full 				Filewriter for full report
	 * @param summary			Filewriter for summary report
	 * @param html				Html filewriter
	 */
	public void process_snp_resultset_summary(ArrayList<SNPRecord> snps,
			int[] library_ids, EnsemblMaps map, int min_obs, int min_cov,
			float min_percent, float max_normal_ratio, float percent_diff,
			FileOut full, FileOut summary, HTMLOut html) {

		if (!init_cnc_count) {
			get_max_cnc_counts();
		}

		if (library_ids != null && library_ids.length == 1 && getObsCovForLib == null) {
			createObsCovForLib();
		}
		
		ArrayList<SNP> t = new ArrayList<SNP>();	
		int count = 1;
		for (SNPRecord s : snps) {		
			//LB.debug("processing " + s.get_id());
			if (count % 1000 == 0 ){
				LB.debug(count +" snps processed");
				count ++;
			}
		
			int var_obs = -1; 
			int coverage = -1;
			int homozygous = -1;
			int alignerId = -1;
			
			if (library_ids != null && library_ids.length == 1) {
				PSQLutils.ps_set_param(getObsCovForLib, 1, s.get_id());
				PSQLutils.ps_set_param(getObsCovForLib, 2, library_ids[0]);
				ResultSet rs3 = PSQLutils.ps_get_resultset(getObsCovForLib);
				while (PSQLutils.do_next(rs3)) {
					var_obs = PSQLutils.get_field_Integer(rs3, "variation_obs");
					coverage = PSQLutils.get_field_Integer(rs3, "coverage");
					homozygous = PSQLutils.get_field_Integer(rs3, "homozygous");
				    alignerId = PSQLutils.get_field_Integer(rs3, "aligner_id");
					SNP v = new SNP(s.get_chromosome(), s.get_position(), s.get_new_base(), s.get_snp_cannonical(),
							var_obs, coverage,
							-1,			/*total*/
							-1, 		/*misc*/
							-1d,		/*quality*/
							homozygous,	/*hetrozygous*/							
							s.get_id(), -1, -1, alignerId);
					t.add(v);
				}
				PSQLutils.close_resultset(rs3);
			} else {
				SNP v = new SNP(s.get_chromosome(), s.get_position(), s.get_new_base(), s.get_snp_cannonical(),
						var_obs, coverage,
						-1,			/*total*/
						-1, 		/*misc*/
						-1d,		/*quality*/
						homozygous,	/*hetrozygous*/							
						s.get_id(), -1, -1, alignerId);
				t.add(v);
			}
		}		
		this.getSNVDescriptions(map, t, min_obs, min_cov, min_percent, max_normal_ratio, percent_diff, full, summary, html);		
	}
	

	
	/**
	 * returns Tuple of Cancer and Normal.
	 * @param snp_id
	 * @param lib_id
	 * @return
	 */
	public Tuple<Integer, Integer> getVarTotalCount(int snp_id, int lib_id) {
	
		if (getVarTotalCount == null) {
			createGetVarTotalCount();	
		}
		
		PSQLutils.ps_set_param(getVarTotalCount, 1, snp_id);
		PSQLutils.ps_set_param(getVarTotalCount, 2, lib_id);
		ResultSet cnc = PSQLutils.ps_get_resultset(getVarTotalCount);
		PSQLutils.do_next(cnc);
		int c = PSQLutils.get_field_Integer(cnc, "variation_obs");
		int n = PSQLutils.get_field_Integer(cnc, "coverage");
		PSQLutils.close_resultset(cnc);
		return new Tuple<Integer,Integer>(c, n);
	}
	
	
	// ESCA-JAVA0138:
	public ArrayList<SNPRecord> get_snps_in_region(int[] library_ids, String chromosome,
			int start, int end,	boolean drop_negative_quality) {
	
		if (get_snps_ps_q1 == null) {
			if (library_ids == null || library_ids.length < 1) {
				create_get_snps_ps_q1();
			}else {
				create_get_snps_ps_q1(library_ids, drop_negative_quality);
			}
		}

		if (library_ids != null && library_ids.length == 1 && getObsCovForLib == null) {
			createObsCovForLib();
		}
				
		PSQLutils.ps_set_param(get_snps_ps_q1, 1, chromosome );
		PSQLutils.ps_set_param(get_snps_ps_q1, 2, start );
		PSQLutils.ps_set_param(get_snps_ps_q1, 3, end );
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_snps_ps_q1);
		
		ArrayList<SNPRecord> snps = convertToSNPRecordArray(rs1);
		PSQLutils.close_resultset(rs1);
		
		return snps;		
	}
	
	/**
	 * A simple query to retrieve all of the SNP IDs in a given region.
	 * 
	 * @param library_ids
	 * @param chromosome
	 * @param start
	 * @param end
	 * @param drop_negative_quality
	 * @return
	 */
	// ESCA-JAVA0138:
	public ArrayList<SNPRecord> get_snp_record_in_region(int[] library_ids, String chromosome,
			int start, int end,	boolean drop_negative_quality) {
		if (get_snps_ps_q1 == null) {
			if (library_ids == null || library_ids.length < 1) {
				create_get_snps_ps_q1();
			}else {
				create_get_snps_ps_q1(library_ids, drop_negative_quality);
			}
		}

		PSQLutils.ps_set_param(get_snps_ps_q1, 1, chromosome );
		PSQLutils.ps_set_param(get_snps_ps_q1, 2, start );
		PSQLutils.ps_set_param(get_snps_ps_q1, 3, end );
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_snps_ps_q1);
		
		ArrayList<SNPRecord> snps = convertToSNPRecordArray(rs1);
		
		PSQLutils.close_resultset(rs1);
		return snps;
	}
		
	
	public static ArrayList<String> get_annotations(int snp_id) { 
		if (ps_annotation == null) {
			create_annotations_ps();
		}
		
		PSQLutils.ps_set_param(ps_annotation, 1, snp_id);
		ResultSet rsOc = PSQLutils.ps_get_resultset(ps_annotation);
		
		ArrayList<String> s = new ArrayList<String>();
		while (PSQLutils.do_next(rsOc)) {
			s.add("\tan:\t" +
					PSQLutils.get_field_String(rsOc, "notes") + "\t" +
					PSQLutils.get_field_String(rsOc, "field_name") + "\t" + 
					PSQLutils.get_field_String(rsOc, "description"));
		}
		PSQLutils.close_resultset(rsOc);
		return s;
	}
	
	public static SNP get_snv(int snp_id) { 
		if (ps_get_snp== null) {
			create_get_snps_ps();
		}
		
		PSQLutils.ps_set_param(ps_get_snp, 1, snp_id);
		ResultSet rs3 = PSQLutils.ps_get_resultset(ps_get_snp);
		
		SNP s = null;
		
		if (PSQLutils.do_next(rs3)){
			s = new SNP(PSQLutils.get_field_String(rs3, "chromosome"),
				Integer.valueOf(PSQLutils.get_field_String(rs3, "position")),
				PSQLutils.get_field_String(rs3, "observed").charAt(0), 
				PSQLutils.get_field_String(rs3, "canonical").charAt(0),
				-1 /*obs_snp*/,
				-1 /*obs_ref*/,
				-1 /*total*/,
				-1 /*misc*/,
				-1d /*quality*/,
				-1 /*hetrozygous*/,				
				snp_id, 0 , 0,
				-1 );		/*aligner_id*/
		}
		PSQLutils.close_resultset(rs3);
		return s;	
	}
	
	public static void create_get_snps_ps(){ 
		String ps = "select chromosome, position, canonical, observed from snp as a where a.snp_id = ? ";
		ps_get_snp = psqlu.ps_create(ps);
	}
	
	private static void close_snps_ps(){ 
		PSQLutils.ps_close(ps_get_snp);
	}
	
	public static void create_is_in_normal_ps(int limit, int min_cov_normal, int min_quality) {
		StringBuffer ps = new StringBuffer();
		ps.append("select count(distinct z.name) from "
				+ "(select b.name from observations as a, library as b "
				+ "where a.library_id = b.library_id and b.cancer = false ");
		if (min_quality > -1 ) {
			ps.append("and a.quality >= " + min_quality + " ");
		}
		ps.append("and a.variation_obs >= " + min_cov_normal + " "
				+ "and a.snp_id = ?");
		
		if (limit > 0) {
			ps.append(" limit " + (limit * 2));
		}
		ps.append(") as z");
		ps_get_normal = psqlu.ps_create(ps.toString());
	}
	
	public static void create_is_in_library_ps(int[] library_ids, int limit, int min_cov_normal, int min_quality) {
		StringBuffer ps = new StringBuffer();
		ps.append("select count(library_id) from observations where snp_id = ? and library_id in ("+  library_ids[0]);
		for (int x = 1; x < library_ids.length; x++) {
			ps.append(", " + library_ids[x]);
		}
		ps.append(") ");		
		if (min_quality >= 0) {
			ps.append("and quality >= " + min_quality + " ");
		}
		ps.append("and variation_obs >= " + min_cov_normal + " limit " + limit);
		ps_get_library = psqlu.ps_create(ps.toString());
	}
	
	/**
	 * Gets the counts for the number for cancer and non cancer libraries in the datbase
	 */
	private static void get_max_cnc_counts() {

		String Q_cancer_libraries = "select count (distinct name) from library where cancer = true"; 
		ResultSet l_cancer = psqlu.select_statement(Q_cancer_libraries);
		PSQLutils.do_next(l_cancer);
		cancer_lib_count = (float)PSQLutils.get_field_Integer(l_cancer, 1) / PERCENT;
		PSQLutils.close_resultset(l_cancer);
		
		String Q_normal_libraries = "select count (distinct name) from library where cancer = false"; 
		ResultSet l_normal = psqlu.select_statement(Q_normal_libraries);
		PSQLutils.do_next(l_normal);
		normal_lib_count = (float)PSQLutils.get_field_Integer(l_normal, 1) / PERCENT;
		PSQLutils.close_resultset(l_normal);
		
		init_cnc_count = true;
	}		
	
	public static int get_max_snpid() { 
		String Q_max_count = "select max (snp_id) from snp"; 
		ResultSet rsmax = psqlu.select_statement(Q_max_count);
		PSQLutils.do_next(rsmax);
		int m = PSQLutils.get_field_Integer(rsmax, 1);
		PSQLutils.close_resultset(rsmax);
		return m;
	}
	
	public static int get_count_db_libs() { 
		String Q_max_count = "select count (distinct name) from library"; 
		ResultSet rsmax = psqlu.select_statement(Q_max_count);
		PSQLutils.do_next(rsmax);
		int m = PSQLutils.get_field_Integer(rsmax, 1);
		PSQLutils.close_resultset(rsmax);
		return m;
	}
	
	
	/**
	 * 
	 * @param b			SNV object
	 * @param an		String annotation
	 * @return Returns a header for snv lines in the output
	 */
	private static String snv_header(SNP b, String an) {
		return (b.get_id() + "\t" + b.get_chromosome() + "\t"
				+ b.get_position() + "\t" + b.get_snp_cannonical() + ">>>"
				+ b.get_new_base() + "\t" + an);
	}

	
	/** 
	 * @deprecated
	 * @param libraries
	 * @param map
	 * @param dropNormals
	 * @param min_obs_normal
	 * @param min_cov
	 * @param min_percent
	 * @param max_normal_ratio
	 * @param percent_diff
	 * @param full
	 * @param summary
	 * @param html
	 */
	public void get_cancer_snps(int[] libraries, EnsemblMaps map,
			boolean dropNormals, int min_obs_normal, int min_cov,
			float min_percent, float max_normal_ratio, float percent_diff,
			FileOut full, FileOut summary, HTMLOut html) {
		
		//get things that are found in cancers
		String q = null;
		if (libraries == null || libraries.length == 0) {
			StringBuffer tQ = new StringBuffer();
			tQ.append("select * from snp as a, snpcancernormalcount as b where b.cancer > 0");
			if (dropNormals) {
				tQ.append("and b.normal <= " + dropNormals );
			}
			tQ.append(" and a.snp_id = b.snp_id");
			q = tQ.toString();
		} else {
			StringBuffer tQ = new StringBuffer();
			tQ.append("select c.* from snp as c, snpcancernormalcount as a, observations as b" +
				" where a.snp_id = c.snp_id and a.cancer > 0");
				if (dropNormals) {
					tQ.append(" and a.normal < " + 1);
				}
				tQ.append(" and b.snp_id = a.snp_id and b.library_id in (");
			boolean first = true;
			for (int i : libraries) {
				if (!first) {
					tQ.append(", ");
				} else {
					first = false;
				}
				tQ.append(i);
			}
			tQ.append(")");
			q = tQ.toString();
		}
		 
		LB.debug("Get list of SNPs");
		ResultSet rsGetSNP = psqlu.select_statement(q);
		
		ArrayList<SNPRecord> snps = convertToSNPRecordArray(rsGetSNP);
		
		LB.debug("creating Prepared Statements");
		if (get_snps_ps_byID == null) {
			create_get_snps_by_id ();
		}
		LB.debug("Running Get Snp IDs.");
		
		html.head_standard();
		html.newtable();
		SNPsInRegion.htmlHeader(html);
		
		process_snp_resultset_summary(snps, null, map, min_obs_normal, min_cov,
				min_percent, max_normal_ratio, percent_diff, full, summary,
				html);
		
		PSQLutils.close_resultset(rsGetSNP);
		html.endtable();
	}
	

	
	// ESCA-JAVA0138:
	/**
	 * 
	 * !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	 * Use this as template for min_obs_normal, min_obs_cancer
	 * 
	 * 
	 * Used by Get_all_cancer_SNPs_percentage
	 * 
	 * @param min_obs_normal	Minimum observations for calling a Variant
	 * @param min_obs_cancer	Minimim observations for references in other libraries
	 * @param min_percent		Minimum percent used for calling a Variant (not applied to other libraries.)
	 * @param library			which libraries to look in.
	 * @param min_cov			Minimum coverage (depth) required for recognizing variants.
	 * @param percent_diff		a cutoff to use when assessing percent_diff
	 * @param max_normal_ratio  Maximu matio of normals allowed
	 * @param map 				EnsemblMaps object
	 * @param full				FileOut for full snp report
	 * @param summary 			FileOut for summary snp report
	 * @param html				HTMLOut for report
	 */ 
	public void get_cancer_snps_pd(EnsemblMaps map, String[] library,
			int min_obs_normal, int min_obs_cancer, int min_cov,
			float min_percent, float max_normal_ratio, float percent_diff,
			FileOut full, FileOut summary, HTMLOut html) { 
		
		int max_records = get_max_snpid();
		

		int[] library_ids = new int[library.length];
		for (int i = 0; i < library.length; i++) {
			library_ids[i] = psqlu.get_library_id(library[i]);
		}
		
		html.head_standard();
		html.newtable();
		SNPsInRegion.htmlHeader(html);
		
		String Query1 = "";
		if (library.length < 1 || library[0].compareTo("all") == 0) {
			Query1 = "select c.chromosome, c.position, c.observed, c.canonical, z.snp_id " +
					"from (select distinct a.snp_id from observations as a, library as b " +
					"where a.library_id = b.library_id and b.cancer = true";
			if (min_obs_cancer > 1) {
				Query1 = Query1.concat(" and a.variation_obs >= " + min_obs_cancer);
			}
			if (min_percent > 0) {
				Query1 = Query1.concat(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent);
			}
			Query1 = Query1.concat(" and a.snp_id >= ? and a.snp_id <= ? ) " +
							"as z, snp as c where z.snp_id = c.snp_id");
			
		} else {
			Query1 = "select distinct a.snp_id, b.chromosome, b.position " +
					"from observations as a, snp as b " +
					"where a.snp_id = b.snp_id and ( a.library_id = " + library_ids[0];
			for (int i = 1; i < library.length; i++) {
				Query1 = Query1.concat(" or a.library_id = " + library_ids[i]);
			}
			Query1 = Query1.concat(" )"); 
			if (min_obs_cancer > 1) {
				Query1 = Query1.concat(" and a.variation_obs >= " + min_obs_cancer);
			}
			if (min_percent > 0) {
				Query1 = Query1.concat(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent);
			}		
			Query1 = Query1.concat(" and a.snp_id >= ? and a.snp_id <= ?");
		}
		Query1 = Query1.concat(" order by b.chromosome");
		
		//LB.debug(Query1);
		PreparedStatement psa = psqlu.ps_create(Query1);
						
		int start = 1;
		int end = BATCH_SIZE;
		//int count = 0;
		//int count_passed = 0;
		
		while (start < max_records) {
			
			PSQLutils.ps_set_param(psa, 1, start);
			if (end > max_records) {
				end = max_records;
			}
			PSQLutils.ps_set_param(psa, 2, end);
			//LB.debug("running: " + Query1 + " (with " + start + ", " + end + " )");
			LB.notice("Next batch - " + end );
			ResultSet rsa = PSQLutils.ps_get_resultset(psa);
			
			ArrayList<SNPRecord> snps = convertToSNPRecordArray(rsa);
			
			process_snp_resultset_summary(snps, library_ids, map,
					min_obs_normal, min_cov, min_percent, max_normal_ratio,
					percent_diff, full, summary, html);
			PSQLutils.close_resultset(rsa);	
			start = 1 + end;
			end += BATCH_SIZE;
		}
		PSQLutils.ps_close(psa);
		
		html.endtable();
	}
	
	// ESCA-JAVA0138:
	/**
	 * Used by Get_all_SNPs_Filter_Normals
	 *  
	 * @param min_obs			Minimum observations for calling a Variant
	 * @param min_percent		Minimum percent used for calling a Variant (not applied to other libraries (normals).)
	 * @param samples			which libraries to look in.
	 * @param controls			which libraries to filter on 
	 * @return 					ArrayList<SNV> - a list of all of the SNV's found.
	 */
	public ArrayList<SNP> get_snps_filter_normals(int min_obs,
			float min_percent, String[] samples, String[] controls) { 
		
		int[] samples_ids = new int[samples.length];
		int[] controls_ids = new int[controls.length];
		
		for (int x = 0; x < samples.length; x++) {
			samples_ids[x] = psqlu.get_library_id(samples[x]);
		}
		for (int x = 0; x < controls.length; x++) {
			controls_ids[x] = psqlu.get_library_id(controls[x]);
		}
		
		String Query1 = "select a.snp_id, d.* from snp as d, observations as a " +
				"left join (select distinct snp_id from observations as b " +
				"where b.library_id in ";
		String samp = "(";
		boolean first_time = true;
		for (int i: controls_ids) {
			if (!first_time) {
				samp = samp.concat(", ");
			} else {
				first_time = false;
			}
			samp = samp.concat(String.valueOf(i));
		}
		samp = samp.concat(")");
		Query1 = Query1.concat(samp);
		Query1 = Query1.concat(") as c on a.snp_id = c.snp_id where d.snp_id = a.snp_id and a.library_id in ");
		samp = "(";
		first_time = true;
		for (int i: samples_ids) {
			if (!first_time) {
				samp = samp.concat(", ");
			} else {
				first_time = false;
			}
			samp = samp.concat(String.valueOf(i));
		}
		samp = samp.concat(")");
		Query1 = Query1.concat(samp);
		Query1 = Query1.concat(" and c.snp_id is null");
		if (min_obs > 1) {
			Query1 = Query1.concat(" and a.variation_obs >= " + min_obs);
		}
		if (min_percent > 0) {
			Query1 = Query1.concat(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent);
		}
		Query1 = Query1.concat(" order by d.chromosome");
				
		LB.debug("Running:");
		LB.debug(Query1);
		
		ResultSet rsB = psqlu.select_statement(Query1);
		int count = 0;
		ArrayList<SNP> t = new ArrayList<SNP>();
		while (PSQLutils.do_next(rsB)) {					//while I still have snps id's to process
			count++;
			if (count % PRINT_FREQ == 0) {
				LB.notice(count + " records");
			}
			int snp_id = PSQLutils.get_field_Integer(rsB, "snp_id");
			String chr = PSQLutils.get_field_String(rsB, "chromosome");
			int pos = Integer.valueOf(PSQLutils.get_field_String(rsB, "position"));
			char canonical = PSQLutils.get_field_String(rsB, "canonical").charAt(0);
			char observed = PSQLutils.get_field_String(rsB, "observed").charAt(0);
			
			SNP v = new SNP(chr, pos, observed, canonical, 
					-1 /*obs_snp*/,
					-1 /*obs_ref*/,
					-1 /*total*/,
					-1 /*misc*/,
					-1d /*quality*/,
					-1 /*hetrozygous*/,				
					snp_id, 0, 0,
					-1 );		/*aligner_id*/
			t.add(v);
		}
		PSQLutils.close_resultset(rsB);
		
		return t;
	}
	
	
	
	// ESCA-JAVA0138:
	/**
	 * Used by Get_snps_subtract_normals
	 * 
	 * @param min_obs
	 *            Minimum observations for calling a Variant
	 * @param min_percent
	 *            Minimum percent used for calling a Variant (not applied to
	 *            other libraries (normals).)
	 * @param samples
	 *            which libraries to look in.
	 * @param controls
	 *            which libraries to filter on
	 * @param transcripts
	 *            list of transcripts, from which to obtain coding information
	 * @param max_normals
	 *           integer - number of normals to ignore.
	 * @param min_quality
	 *            default to true - turn to false for special queries where data
	 *            flagged with -1 quality is ok
	 * @param map 
	 * 				The EnsemblMaps object holding the exon/gene/transcr maps.
	 * @return returns an arraylist of string, which represent the output of the snp analysis.
	 * 
	 */
	public ArrayList<String> get_snps_subtract_normals(int min_obs,
			float min_percent, String[] samples, String[] controls, 
			String[] transcripts, EnsemblMaps map, int max_normals,
			int min_quality) { 

		ArrayList<String> output = new ArrayList<String>();
		
		int[] samples_ids = new int[samples.length];
		int[] controls_ids = new int[controls.length];
		int[] transcripts_ids = null;
		if (transcripts != null && transcripts.length == samples.length) {
			transcripts_ids = new int[transcripts.length];
		}
		
		for (int x = 0; x < samples.length; x++) {
			samples_ids[x] = psqlu.get_library_id(samples[x]);
		}
		for (int x = 0; x < controls.length; x++) {
			controls_ids[x] = psqlu.get_library_id(controls[x]);
		}
		if (transcripts != null) {
			for (int x = 0; x < transcripts.length; x++) {
				transcripts_ids[x] = psqlu.get_library_id(transcripts[x]);
			}
		}
		
		
		StringBuffer samp = new StringBuffer("select distinct a.snp_id, b.chromosome from observations as a, snp as b " +
				"where a.snp_id = b.snp_id and a.library_id in (");
		boolean first_time = true;
		for (int i: samples_ids) {
			if (!first_time) {
				samp.append(", ");
			} else {
				first_time = false;
			}
			samp.append(String.valueOf(i));
		}
		samp.append(")");
		
		if (min_obs > 1) {
			samp.append(" and a.variation_obs >= " + min_obs); //min_obs
		}
		if (min_percent > 0) {
			samp.append(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent);
		}	
		samp.append(" order by b.chromosome");
		
		
		LB.notice("Preparing Queries...");
		String q1 = "select " +
				"case when b.snp_id is not null then 'R' else cast(a.variation_obs as text) end as result " +
				"from observations as a left join (select * from observations where snp_id = ? and library_id = ? limit 1) as b " +
				"on (a.snp_id = b.snp_id) where a.snp_id = ? and a.library_id = ?";
		PreparedStatement s1 = psqlu.ps_create(q1);
		String q2 = "select variation_obs, coverage from observations where snp_id = ? and library_id = ?";
		PreparedStatement s2 = psqlu.ps_create(q2);
		
		create_is_in_normal_ps(max_normals, 1, min_quality );
		create_get_snps_ps();
	
		LB.notice("Running Main Query...");
		ResultSet rs1 = psqlu.select_statement(samp.toString());
		LB.notice("Processing Results...");
		
		StringBuffer header = new StringBuffer();
		header.append("snp_id");
		for (int x = 0; x < samples_ids.length; x++) {
			header.append("\t" + samples[x]);
		}
		output.add(header.toString());
		LB.notice(header.toString());
	
		while (PSQLutils.do_next(rs1)) {
			int snp_id = PSQLutils.get_field_Integer(rs1, "snp_id");
			String[] columns  = new String[samples.length];
			
			boolean toprint = true;
			int count = 0;
			if (max_normals > 0) {
				PSQLutils.ps_set_param(ps_get_normal, 1, snp_id);
				if (PSQLutils.ps_get_count(ps_get_normal) >= max_normals) {	
					continue;							//this loop will drop any snp found in any normal with no threshold.
				}
			}
			for (int x = 0; x < samples_ids.length; x++) {
				PSQLutils.ps_set_param(s1, 1, snp_id);
				PSQLutils.ps_set_param(s1, 2, controls_ids[x]);
				PSQLutils.ps_set_param(s1, 3, snp_id);
				PSQLutils.ps_set_param(s1, 4, samples_ids[x]);
				ResultSet rs2 = PSQLutils.ps_get_resultset(s1);
				if (PSQLutils.do_next(rs2)) {
					columns[x] = PSQLutils.get_field_String(rs2, "result");
					if (columns[x].equals("R")) {
						//toprint = false;
					} else {
						count +=1;
					}
					
				} else {
					columns[x] = "N";
				}
				PSQLutils.close_resultset(rs2);
				
				if (transcripts_ids != null) {
					PSQLutils.ps_set_param(s2, 1, snp_id);
					PSQLutils.ps_set_param(s2, 2, transcripts_ids[x]);
					ResultSet rs3 = PSQLutils.ps_get_resultset(s2);
					if (PSQLutils.do_next(rs3)) {
						columns[x] = columns[x].concat("(" +
								PSQLutils.get_field_Integer(rs3, "variation_obs") + "/" +  
								PSQLutils.get_field_Integer(rs3, "coverage") + ")"); 
					}
					PSQLutils.close_resultset(rs3);
				}
			}
			
			
			if (toprint) {
				StringBuffer sb = new StringBuffer();
				sb.append(snp_id);
				for (String s : columns) {
					sb.append("\t"+ s);
				}
				sb.append("\t" + count);
				output.add(sb.toString());
				//LB.notice(sb.toString());
				
				SNP b = get_snv(snp_id);
				ArrayList<Exon> exons = map.get_exons(b.get_chromosome(), b.get_position());
				
				if (exons != null && exons.size() > 0) {
					ArrayList<String> summaries = SNP_Analysis.is_coding(LB, exons, b.get_chromosome(), b.get_position(), 
							b.get_snp_cannonical(), b.get_new_base());
					if (summaries.isEmpty()) {
						output.add(snv_header(b, "intron"));
						/*LB.notice(b.get_id() + "\t" + b.get_chromosome() + "\t"
								+ b.get_position() + "\t" + b.get_snp_cannonical() + ">>>"
								+ b.get_new_base() + "\t" + "intron");*/
						//LB.debug("writing intron");
					} else {
						output.add(snv_header(b, "exon"));
						/*LB.notice(b.get_id() + "\t" + b.get_chromosome() + "\t"
								+ b.get_position() + "\t" + b.get_snp_cannonical() + ">>>"
								+ b.get_new_base() + "\t" + "exon");*/
						//LB.debug("writing exon");
						 // ESCA-JAVA0049:  ignore depth warning.
						for (String str : summaries) {
							output.add("\t" + str);
							/*LB.notice("\t" + str);*/
						}
					}
					summaries.clear();
				} else {
					//LB.debug("writing none");
					output.add(snv_header(b, "none"));
					/*LB.notice(b.get_id() + "\t" + b.get_chromosome() + "\t"
							+ b.get_position() + "\t" + b.get_snp_cannonical() + ">>>"
							+ b.get_new_base() + "\t" + "none");*/
				}
				ArrayList<String> annot = get_annotations(snp_id);
				for ( String a : annot) {
					output.add(a);
					/*LB.notice(a);*/
				}
			}
		}
		close_snps_ps();
		close_is_in_normal_ps();
		PSQLutils.close_resultset(rs1);
		PSQLutils.ps_close(s1);
		return output;
	}
	
	
	private static ArrayList<SNP> do_filtering (HashSet<Integer> sample, int drop_normals, boolean drop_libs) { 
		int count = 0;
		ArrayList<SNP> t = new ArrayList<SNP>();
		for (int s : sample) {
			boolean use = true;
			if (drop_normals > 0) {
				PSQLutils.ps_set_param(ps_get_normal, 1, s);
				if (PSQLutils.ps_get_count(ps_get_normal) >= drop_normals) {	//this loop will drop any snp found in any normal.	
					use = false;
				}
			}
			if (drop_libs && use) {
				PSQLutils.ps_set_param(ps_get_library, 1, s);
				if (PSQLutils.ps_get_count(ps_get_library) > 0 ) {
					use = false;
				}
			}	
			if (use) {
				t.add(SNPsInRegion.get_snv(s));
			}
			count++;
			if (count % 100000 == 0) {
				LB.notice(count + " records processed");
			}
		}
		return t;
	}
	

	private static ArrayList<TreeNode> rec_nodes_at_dep(TreeNode t, int dep, int cur) {
		ArrayList<TreeNode> l = new ArrayList<TreeNode>();
		if (t == null) {
			return null;
		}
		cur +=1;
		if (dep == cur) { 
			if (t.get_node_yes() != null) {
				l.add(t.get_node_yes());
			}
			if (t.get_node_no() != null) {
				l.add(t.get_node_no());
			}
		} else {
			ArrayList<TreeNode> z=rec_nodes_at_dep(t.get_node_no(), dep, cur);
			if (z != null) {
				l.addAll(z);
			}
			z = rec_nodes_at_dep(t.get_node_yes(), dep, cur);
			if (z != null) {
				l.addAll(z);
			}
		}
		return l;
	}
	
	private static ArrayList<TreeNode> get_all_nodes_at_depth(TreeNode root, int depth) {
		return rec_nodes_at_dep(root, depth, 0);		
	}
	
	private static TreeNode get_all_no_node(TreeNode root, int depth) {
		TreeNode c = root;
		for (int x = 0; x <= depth - 1; x++ ) {
			c = c.moveto_node_no();				//creates if necessary.
		}
		c = c.moveto_node_yes();
		return c;
	}
	
	
	private static String translate_flags(String flags, String[] labels) {
		String[] set = flags.split(",");
		StringBuffer sb = new StringBuffer();
		int i = 0;
		for (String s : set) {
			if (s.equalsIgnoreCase("R")) {
				continue;
			}
			if (s.equals("1")) {
				if (sb.length() != 0) {
					sb.append(" ");
				}
				sb.append(labels[i]);
			}
			i += 1;
		}
		return sb.toString(); 
		
	}	
	
	
	// ESCA-JAVA0138:
	/**
	 * Used by IdentifyOverlaps
	 * 
	 * 
	 * The code looks for compound heterozygous mutations in two siblings with
	 * no other family member information.
	 * 
	 * @param output_path
	 * 				Location to which all of the files should be written.
	 * @param map 
	 * 				The ensembl map objects.
	 * @param min_percent
	 * @param drop_normals
	 * @param percent_diff
	 * @param min_obs
	 * @param min_cov
	 * @param min_quality
	 * @param max_normal_ratio
	 * @param libraries_filter
	 * @param libraries_dataset
	 * @param html			HTMLOut file
	 * 
	 */
	public/* ArrayList<SNV> */void get_common_snps(EnsemblMaps map,
			String[] libraries_dataset, String[] libraries_filter, int min_obs,
			int min_cov, float min_percent, float max_normal_ratio, float percent_diff,
			String output_path, int drop_normals, int min_quality, HTMLOut html) {
	
		int[] drop_lib_ids = null;
		int[] datset_ids = null;
		
		boolean drop_libs = false;
		if (libraries_filter != null ) {
			drop_lib_ids = new int[libraries_filter.length];
			drop_libs = true;
			for (int i= 0 ; i <libraries_filter.length; i++) {
				drop_lib_ids[i] = psqlu.get_library_id(libraries_filter[i]);
			}
		}
		
		datset_ids = new int[libraries_dataset.length];
		for (int i= 0 ; i <libraries_dataset.length; i++) {
			datset_ids[i] = psqlu.get_library_id(libraries_dataset[i]);
		}
		
		String query_dataset = "select distinct snp_id from observations where library_id = ?"
				+ " and variation_obs >= " + min_obs							   //TODO: min obs cancer	
				+ " and variation_obs/cast(coverage as float) >= " + min_percent;  //TODO: min percent cancer

		PreparedStatement ps_ds = psqlu.ps_create(query_dataset);
		TreeNode root = new TreeNode("R");
		
		LB.debug("phase1 - building tree");
		long start = System.currentTimeMillis();
		int depth = 0;
		for (int i : datset_ids ) {
			HashSet<Integer> current_list = new HashSet<Integer>();

			PSQLutils.ps_set_param(ps_ds, 1, i);
			ResultSet rsa = PSQLutils.ps_get_resultset(ps_ds);

			while (PSQLutils.do_next(rsa)) {
				current_list.add(PSQLutils.get_field_Integer(rsa, 1));
			}
			PSQLutils.close_resultset(rsa);
			
			if (depth == 0 ) {
				root.moveto_node_yes().AddBatch(current_list.toArray(new Integer[current_list.size()]));
			} else {
				ArrayList<TreeNode> nlist = get_all_nodes_at_depth(root, depth);
				for (TreeNode tn : nlist) {
					Integer[] snp_list = current_list.toArray(new Integer[current_list.size()]);
					for (int snp : snp_list) {
						if (tn.contains(snp)) {
							tn.Move_to_yes(snp);
						}
					}
					tn.pushdown_to_no();
				}
				TreeNode allN = get_all_no_node(root, depth);
				allN.AddBatch(current_list.toArray(new Integer[current_list.size()]));
			}
			depth += 1; 			//visit all nodes @ depth = depth
		}

		
			
		ArrayList<TreeNode> nlist = get_all_nodes_at_depth(root, datset_ids.length);
		LB.notice("Before Filtering:");
		for (TreeNode tn : nlist) {
			String descr = translate_flags(tn.get_flags(), libraries_dataset);
			LB.notice("\tIn " + descr + " :\t" + tn.get_values_size());
		}
			
		/*  filtering code */
		if (drop_lib_ids != null) {
			create_is_in_library_ps(drop_lib_ids, 1, min_obs, min_quality);
		}
		create_is_in_normal_ps(drop_normals, 1, min_quality );
		create_get_snps_ps();

		
		LB.debug("Processing took " + (System.currentTimeMillis()-start)/1000 + " seconds.");	
		/*TreeNode.Tree_Status(root);*/			//debugging code - now disabled in TreeNode
		
		LB.debug("phase2 - filtering");
		HashMap<String, Integer> post_filter = new HashMap<String, Integer>();
		nlist = get_all_nodes_at_depth(root, datset_ids.length);
		for (TreeNode tn : nlist) {
			String descr = translate_flags(tn.get_flags(), libraries_dataset);
			HashSet<Integer> t = tn.get_hashset_values();
			ArrayList<SNP> snvs_list = do_filtering (t, drop_normals, drop_libs);
			post_filter.put(descr, snvs_list.size());
			
			SNP[] temp_snv = snvs_list.toArray(new SNP[snvs_list.size()]);
			Arrays.sort(temp_snv);
			snvs_list = new ArrayList<SNP>(Arrays.asList(temp_snv));
			descr = descr.replaceAll(" ", "_");
			FileOut full = new FileOut(LB, output_path + descr + ".rpt" , false);
			FileOut summary = new FileOut(LB, output_path + descr + ".summary" , false);
			LB.debug("printing out to " + descr + "  - number of snvs: " + snvs_list.size());
			this.getSNVDescriptions(map, snvs_list, min_obs, min_cov,					// min_* for db.
					min_percent, max_normal_ratio, percent_diff, full, summary, html); 
			full.close();
			summary.close();
		}
		
		LB.notice("After Filtering:");
		Set<String> t = post_filter.keySet();
		for (String s : t) {
			LB.notice("\tIn " + s + " :\t" + post_filter.get(s));
		}
		
	}

	public void getSNVDescriptions(EnsemblMaps map, ArrayList<SNP> t,
			int min_obs, int min_cov, float min_percent,
			float max_normal_ratio, float percent_diff, FileOut full,
			FileOut summary, HTMLOut html) {
		
		if (getSnvDescription == null) {
			createSnvDescriptionPS(min_obs, min_cov, min_percent);
		}
		
		if (libraryInfo == null) {
			createLibraryInfo();  			//also creates LibraryCancerInfo;
		}
		
		if (AlignerInfo== null) {
			createAlignerInfo();
		}
		
		if (!init_cnc_count) {			//gets max number of cancer and normal libraries.
			get_max_cnc_counts();
		}

		if (colours == null) {
			colours = new HashMap<String, RGBcolour>();
		}
		
		SNP[] to_print = t.toArray( new SNP[t.size()]);
		t.clear();
		Arrays.sort(to_print);
		
		int last_id = -1;
		HashSet<String> ns_sequence = new HashSet<String>();		//non synonymous SNPdetails
		boolean syn = false;			//synonymous SNP details
		HashSet<String> seq_summary = new HashSet<String>();
		StringBuffer Last_info = new StringBuffer();
		StringBuffer ns_transcripts = new StringBuffer();	
		StringBuffer s_transcripts = new StringBuffer();
		
		for (SNP s: to_print) {
		
			ArrayList<String> table_data = new ArrayList<String>();
			ArrayList<String> table_prop = new ArrayList<String>();
			
			/* Get all other libraries, and the snp counts for normal/cancer */
			PSQLutils.ps_set_param(getSnvDescription, 1, s.get_id());
			ResultSet rs3 = PSQLutils.ps_get_resultset(getSnvDescription);
			ArrayList<String> all_oth_libs = new ArrayList<String>();
			int cancer_count = 0;
			int normal_count = 0;
			HashSet<Integer> libids = new HashSet<Integer>(); 		//prevents double counting of libraries in cancer/normal count.
			HashMap<String, Integer> lib_types = new HashMap<String, Integer>();	//mapping number of libs with type.
			StringBuffer libNames = new StringBuffer();
			
			
			while (PSQLutils.do_next(rs3)) {
				int libID = PSQLutils.get_field_Integer(rs3, "library_id");
				String lib_info = libraryInfo.get(libID);
				boolean cancer = false;
				if(!libraryCancerInfo.containsKey(libID)) {
					LB.notice("New library detected being loaded into the database - refreshing library table export.");
					libraryInfo.clear();
					libraryCancerInfo.clear();
					libraryInfo = null;
					libraryCancerInfo = null;
					createLibraryInfo();
					lib_info = libraryInfo.get(libID);
				}
				if (!libids.contains(libID)) {
					cancer = libraryCancerInfo.get(libID);
					if (cancer) {
						cancer_count += 1;
						String n = lib_info.split("\t")[0];
						if (libNames.toString().equals("")) {
							libNames.append(n);
						} else {
							libNames.append("," + n);
						}						
					} else {
						normal_count += 1;
					}
					libids.add(libID);
				} 
				String[] lib_info_split = lib_info.split("\t");
				String c_type = "unknown";
				if (!cancer) {
					c_type = "normal";
				} else if (lib_info_split.length > 5) {  
					c_type = lib_info_split[5].toLowerCase();
				}
				//LB.debug("recording: " +  c_type);
				if (!lib_types.containsKey(c_type)) {
					lib_types.put(c_type, 1);
				} else {
					int q = lib_types.get(c_type) +1;
					lib_types.put(c_type, q);
				}
				
				int het = PSQLutils.get_field_Integer(rs3, "homozygous");
				all_oth_libs.add("\t" + PSQLutils.get_field_Integer(rs3, "variation_obs") +
						"\t" + PSQLutils.get_field_Integer(rs3, "coverage") +
						"\t" + lib_info +
						"\t" + AlignerInfo.get(PSQLutils.get_field_Integer(rs3, "aligner_id")) +
						"\t" + ((het == 1) ? "heterozygous" : ((het == 0)? "homozygous" :"uncalled") ));
			}			
			PSQLutils.close_resultset(rs3);	
			/* Tests on frequency in population */
			if (cancer_count + normal_count == 0) {
				continue;
			}
			float cancer_n = (float)cancer_count/cancer_lib_count;
			float normal_n = (float)normal_count/normal_lib_count;
			float diff = cancer_n - normal_n;
			float n_ratio = (float)normal_count/(normal_count + cancer_count);
			float c_ratio = (float)cancer_count/(normal_count + cancer_count);
			if (max_normal_ratio > 0 && n_ratio > max_normal_ratio) {
				continue;
			}
			if (percent_diff > 0 && diff < percent_diff) {
				continue;
			}

			//LB.debug(s.get_aligner_id() + "\t" + AlignerInfo.get(s.get_aligner_id()));

			/* Begin working with new SNP */
			StringBuffer soline = new StringBuffer();
			soline.append(s.get_id() + "\t" +
					s.get_chromosome() + "\t" +
					s.get_position() + "\t" +
					s.get_snp_cannonical() + "\t" +
					s.get_new_base() + "\t" +
					s.get_coverage_snp() + "\t" +
					s.get_coverage_ref() + "\t" +
					((s.get_hetrozygous() == 1) ? "heterozygous" : ((s.get_hetrozygous() == 0)? "homozygous" :"uncalled") ) 
					+ "\t" +
					AlignerInfo.get(s.get_aligner_id()) + "\t"
					);

			table_data.add(String.valueOf(s.get_id()));					table_prop.add("");
			table_data.add(s.get_chromosome());							table_prop.add("");
			table_data.add(String.valueOf(s.get_position()));			table_prop.add("");
			table_data.add(String.valueOf(s.get_snp_cannonical()));		table_prop.add("");
			table_data.add(String.valueOf(s.get_new_base()));			table_prop.add("");
			table_data.add(String.valueOf(s.get_coverage_snp()));		table_prop.add("");
			table_data.add(String.valueOf(s.get_coverage_ref()));		table_prop.add("");
			table_data.add((s.get_hetrozygous() == 1) ? "heterozygous" : ((s.get_hetrozygous() == 0)? "homozygous" :"uncalled"));
																		table_prop.add("");
		//	table_data.add(AlignerInfo.get(s.get_aligner_id()));
		//																table_prop.add("");
			table_data.add(String.valueOf(cancer_count + " - " + normal_count));
				int red = (int)(255 * ((c_ratio*3)-1));
				if (red < 0)     { red = 0; }
				if (red > 255)   { red = 255; }
				int green = (int)(c_ratio*3*255);
				if (green > 255) {
					green = (c_ratio < 2f/3) ? 255 : (int)(255 *3 *  (1 -c_ratio));
				}
				if (green < 0 )  { green = 0; }
				int blue = (int)(255*(1-(c_ratio*3)));
				if (blue < 0)    { blue = 0; }

						table_prop.add("style=\"background-color:rgb(" + red + "," + 
										green + "," + blue + ")\"");

			StringBuffer cancer_type_desc = new StringBuffer();
			cancer_type_desc.append("<div>");

			String[] lib_array = new String[lib_types.size()];
			lib_array = lib_types.keySet().toArray(lib_array);
			Arrays.sort(lib_array);
			for (String z: lib_array) {
				if (z.equalsIgnoreCase("normal")) {
					continue;
				}
				int l = lib_types.get(z);
				if (!colours.containsKey(z)) {
					colours.put(z, new RGBcolour());
				}				
				cancer_type_desc.append("<div style=\"height:10pt;width:" + l
						+ "pt;background:" + colours.get(z).toHex()
						+ ";float:left;\" title=\"" + z + "\"></div>");
			}
			cancer_type_desc.append("</div>");
			table_data.add(cancer_type_desc.toString());				table_prop.add("");

			String chr = s.get_chromosome();
			if (chr.equalsIgnoreCase("m")) {
				chr = "MT";
			}
			if (s.get_id() == last_id) {
				for (String st : ns_sequence) {
					summary.writeln(soline.toString() + "\t" + "NS" + "\t" + Last_info.toString() 
							+ "\t" + st + "\t" + ns_transcripts.toString());
				}
				if (syn) {
					summary.writeln(soline.toString() + "\t" + "SYN" + "\t" + Last_info.toString() 
							+ "\t" + s_transcripts.toString());
				}
				continue;
			} else {
				ns_sequence.clear();
				syn = false;
				seq_summary.clear();
				ns_transcripts = new StringBuffer();
				s_transcripts = new StringBuffer();
				Last_info = new StringBuffer();
			}			
			if (chr.endsWith("_random")) {
				full.writeln(s.get_id() + "\t" + s.get_chromosome() + "\t" + s.get_position() + "\t" + "not-annotated");
			} else {

				ArrayList<Gene> ge = map.get_genes(chr, s.get_position());			
				if (ge != null && ge.size() > 0) {
					ArrayList<Exon> ex = map.get_exons(chr, s.get_position());
					if (ex != null && ex.size() > 0) {
						//LB.debug("exons found inside :" + ex.size());
						ArrayList<String> summaries = SNP_Analysis.is_coding(LB, ex, chr, s.get_position(),
								s.get_snp_cannonical(), s.get_new_base());
						if (summaries.isEmpty()) {
							//LB.debug("writing non-coding");
							full.writeln(s.get_id() + "\t" + s.get_chromosome() + "\t" + s.get_position() + "\t" + "non-coding");
							Last_info.append("non-coding" + "\t");		
							table_data.add("non-coding");
							table_prop.add("");
						} else {
							StringBuffer gene_names = new StringBuffer();
							for (Exon x : ex) {
								if (gene_names.length() < 1) { 
									gene_names.append(x.getGene().getDisplayName());
								} else {
									gene_names.append("," + x.getGene().getDisplayName());
								}
							}
							full.writeln(s.get_id() + "\t" + s.get_chromosome() + "\t" + s.get_position() + "\t" + "exon" 
									+ "\t" + gene_names.toString());
							//	LB.debug("writing exon");
							boolean first_ns = true;
							boolean first_syn = true;
							boolean first_UTR = true;
							String var_type = "";
							
							for (String str : summaries) {
								//LB.debug(str);							
								full.writeln("\t" + str);
								if (str.contains("ns")) {
									if (first_ns) {
										if (!var_type.equals("")) {
											var_type += "\nnon-synonymous";
										} else {
											var_type += "non-synonymous";
										}
									}
									first_ns = false;
									String[] tr = str.split("\t");
									if (ns_transcripts.length() != 0) {
										ns_transcripts.append(":");
									}
									ns_transcripts.append(tr[6]);
									if (!ns_sequence.contains(tr[7] + "\t" + tr[8] + "\t" + tr[9])) {
										ns_sequence.add(tr[7] + "\t" + tr[8] + "\t" + tr[9]);
									}
									String tr_key = tr[6] + "\t" + tr[7] + "\t" + tr[8];
									if (!seq_summary.contains(tr_key)) {
										seq_summary.add(tr_key);
									}
								} if (str.contains("syn:")) {
									if (first_syn) {
										if (!var_type.equals("")) {
											var_type += "\nsynonymous";
										} else {
											var_type += "synonymous";
										}
										first_syn = false;
										for (Gene g : ge) {
											if (!seq_summary.contains(g.getDisplayName())) {
												seq_summary.add(g.getDisplayName());	
											}
										}
									}
									String[] tr = str.split("\t");
									if (s_transcripts.length() != 0) {
										s_transcripts.append(":");
									}
									s_transcripts.append("\t\t\t" + tr[4]);
									syn = true;	
								} if (str.contains("UTR")) {
									if (first_UTR) {
										if (!var_type.equals("")) {
											var_type += "UTR";
										} else {
											var_type += "UTR";
										}
										first_UTR = false;
										for (Gene g : ge) {
											if (!seq_summary.contains(g.getDisplayName())) {
												seq_summary.add(g.getDisplayName());
											}
										}
									}
								}								
							}
							table_data.add(var_type);
							if (var_type.contains("non-synonymous")) {
								table_prop.add("style=\"background-color:rgb(220,220,220)\"");
							} else {
								table_prop.add("");
							}
						}
						summaries.clear();
					} else {
						StringBuffer gene_names = new StringBuffer();
						for (Gene x : ge) {
							if (gene_names.length() < 1) { 
								gene_names.append(x.getDisplayName());
							} else {
								gene_names.append("," + x.getDisplayName());
							}
						}
						full.writeln(s.get_id() + "\t" + s.get_chromosome() + "\t" + s.get_position() + "\t" + "intron" +
								"\t" + gene_names.toString());
						Last_info.append("intron" + "\t");
						table_data.add("intron");
						table_prop.add("");
						//	LB.debug("writing intron");
						for (Gene g : ge) {
							if (!seq_summary.contains(g.getDisplayName())) {
								seq_summary.add(g.getDisplayName());
							}
						}
					}
				} else {
					//LB.debug("writing none");
					full.writeln(s.get_id() + "\t" + s.get_chromosome() + "\t" + s.get_position() + "\t" + "none");
					Last_info.append("none" + "\t");
					table_data.add("none");
					table_prop.add("");
				}
			}

			/* Process list of other libraries, gathered at start */
			for (String oth_lib: all_oth_libs) {
				full.writeln(oth_lib);
			}
			
			ArrayList<String> annot = get_annotations(s.get_id());
			/* dbSNP annotation + darned */
			boolean dbsnp = false;
			boolean darned = false;
			String dbsnp_annot = "";
			String dbsnp_ref = "";
			for ( String a : annot) {
				full.writeln(a);
				if (a.contains("dbsnp")) {
					dbsnp = true;
					String[] b =a.split("\t");
					dbsnp_annot = b[3];
					dbsnp_ref = b[2];
				}
				if (a.contains("Darned")) {
					darned = true;
				}
			}
			if (dbsnp) {
				Last_info.append(dbsnp_annot + "\t");		// indicates whether its from dbSNP129 or dbSNP130
				table_data.add("<a href=\"http://www.ncbi.nlm.nih.gov/projects/SNP/snp_ref.cgi?rs="
						+ dbsnp_ref + "\">" + dbsnp_ref + "</a>");
				table_prop.add("");
			} else {
				Last_info.append("nds\t");
				table_data.add("nds");
				table_prop.add("");
			}
			if (darned) {
				Last_info.append("RNAEdit\t");
				table_data.add("RNAEdit");
				table_prop.add("");
			} else {
				Last_info.append("nre\t");
				table_data.add("nre");
				table_prop.add("");
			}
			/* number of cancer and normal libraries where SNV is found */
			Last_info.append(cancer_count + "\t" + normal_count);
			
			for (String st : ns_sequence) {
				summary.writeln(soline.toString() + 
						"\t" + "NS" + 
						"\t" + Last_info.toString() + 
						"\t" + st + 
						"\t" + ns_transcripts.toString() + 
						"\t" + libNames.toString());
		    }			
			if (syn) {
				summary.writeln(soline.toString() + "\t" + "SYN" + "\t" + Last_info.toString() 
						+ "\t" + s_transcripts.toString());
			}
			
			String ss = "";
			boolean first = true;
			for (String st : seq_summary) {
				if (!first) {
					ss += "<br>";
				}
				ss += st;
				first = false;
			}
			
			
			table_data.add(ss);
			table_prop.add("");
			
			last_id = s.get_id();
			
			if (html != null) {	//assume we're in the body and in a table - we're just doing rows. 
				html.tableRow(table_data, table_prop);
			}
		}
	}

	
	public static ArrayList <String> getSNVgeneAnnotations(SNP s, EnsemblMaps map){
		
		String chr = s.get_chromosome();
		ArrayList <String> res = new ArrayList <String> ();
		
		if (chr.endsWith("_random")){
			res.add("not-annotated");
			return res;
		}

		HashSet<String> ns_sequence = new HashSet<String>();		//non synonymous SNPdetails
		boolean syn = false;			//synonymous SNP details
		HashSet<String> seq_summary = new HashSet<String>();
		StringBuffer Last_info = new StringBuffer();
		StringBuffer ns_transcripts = new StringBuffer();	
		StringBuffer s_transcripts = new StringBuffer();

		ArrayList<Gene> ge = map.get_genes(chr, s.get_position());			
		if (ge != null && ge.size() > 0) {
			ArrayList<Exon> ex = map.get_exons(chr, s.get_position());
			if (ex != null && ex.size() > 0) {
				LB.debug("exons found inside :" + ex.size());
				ArrayList<String> summaries = SNP_Analysis.is_coding(LB, ex, chr, s.get_position(),
						s.get_snp_cannonical(), s.get_new_base());
				if (summaries.isEmpty()) {
					LB.debug("writing non-coding");
					Last_info.append("non-coding" + "\t");		
				} else {
					StringBuffer gene_names = new StringBuffer();
					for (Exon x : ex) {
						if (gene_names.length() < 1) { 
							gene_names.append(x.getGene().getDisplayName());
						} else {
							gene_names.append("," + x.getGene().getDisplayName());
						}
					}
					LB.debug("writing exon");
					boolean first_ns = true;
					boolean first_syn = true;
					boolean first_UTR = true;
					String var_type = "";
					
					for (String str : summaries) {
						//LB.debug(str);							
						if (str.contains("ns")) {
							if (first_ns) {
								if (!var_type.equals("")) {
									var_type += "\nnon-synonymous";
								} else {
									var_type += "non-synonymous";
								}
							}
							first_ns = false;
							String[] tr = str.split("\t");
							if (ns_transcripts.length() != 0) {
								ns_transcripts.append(":");
							}
							ns_transcripts.append(tr[6]);
							if (!ns_sequence.contains(tr[7] + "\t" + tr[8] + "\t" + tr[9])) {
								ns_sequence.add(tr[7] + "\t" + tr[8] + "\t" + tr[9]);
							}
							String tr_key = tr[6] + "\t" + tr[7] + "\t" + tr[8];
							if (!seq_summary.contains(tr_key)) {
								seq_summary.add(tr_key);
							}
						} if (str.contains("syn:")) {
							if (first_syn) {
								if (!var_type.equals("")) {
									var_type += "\nsynonymous";
								} else {
									var_type += "synonymous";
								}
								first_syn = false;
								for (Gene g : ge) {
									if (!seq_summary.contains(g.getDisplayName())) {
										seq_summary.add(g.getDisplayName());	
									}
								}
							}
							String[] tr = str.split("\t");
							if (s_transcripts.length() != 0) {
								s_transcripts.append(":");
							}
							s_transcripts.append("\t\t\t" + tr[4]);
							syn = true;	
						} if (str.contains("UTR")) {
							if (first_UTR) {
								if (!var_type.equals("")) {
									var_type += "UTR";
								} else {
									var_type += "UTR";
								}
								first_UTR = false;
								for (Gene g : ge) {
									if (!seq_summary.contains(g.getDisplayName())) {
										seq_summary.add(g.getDisplayName());
									}
								}
							}
						}								
					}
				}
				summaries.clear();
			} else {
				StringBuffer gene_names = new StringBuffer();
				for (Gene x : ge) {
					if (gene_names.length() < 1) { 
						gene_names.append(x.getDisplayName());
					} else {
						gene_names.append("," + x.getDisplayName());
					}
				}
				Last_info.append("intron" + "\t" + gene_names.toString());
				//	LB.debug("writing intron");
				for (Gene g : ge) {
					if (!seq_summary.contains(g.getDisplayName())) {
						seq_summary.add(g.getDisplayName());
					}
				}
			}
		} else {
			LB.debug("writing none");
			Last_info.append("none" + "\t");
		}

		boolean wrote = false;
		for (String st : ns_sequence) {
			res.add("NS" + 
					"\t" + st + 
					"\t" + ns_transcripts.toString());
			wrote = true;
	    }			
		if (syn) {
			res.add("SYN" + "\t" + s_transcripts.toString());
			wrote = true;
		}

		if (!wrote){
			res.add(Last_info.toString());
		}
		return res;
	}
	
	public static final String summaryHeader() {
		return "snp id\tchromosome\tposition\tcanonical\tobserved\t\tvar cov.\ttotal cov.\tHet\t" +
				"Aligner\tSNP caller\tType\tdbSNP\tDARNED\tcancer libs\t" +
				"normal libs\tAA.change\tFlanking\tgene Name";
	}



	public static final String fullHeader() {
		return "snp id\tchromosome\tposition\n" +
				"ns:  Non Synonymous mutation\n" +
				"syn: Synonymous mutation\n" +
				"an:  annotation\n" +
				"other: var_obs\ttotal cov.\tlibrary\tcancer\tcell_line\tlocation\ttype\tdescription\taligner\tsnp_caller\thet";
	}

	
	public static final void htmlHeader(HTMLOut html) {
		ArrayList<String> table_data = new ArrayList<String>();
		ArrayList<String> table_prop = new ArrayList<String>();
		
		table_data.add("SNP_ID");						table_prop.add("class=\"header\"");
		table_data.add("Chr");							table_prop.add("class=\"header\"");
		table_data.add("Position");						table_prop.add("class=\"header\"");
		table_data.add("ref");							table_prop.add("class=\"header\"");
		table_data.add("obs");							table_prop.add("class=\"header\"");
		table_data.add("var");							table_prop.add("class=\"header\"");
		table_data.add("cov");							table_prop.add("class=\"header\"");
		table_data.add("het");							table_prop.add("class=\"header\"");
		table_data.add("c - n");						table_prop.add("class=\"header\"");
		table_data.add("Library composition");			table_prop.add("class=\"header\"");
		table_data.add("type");							table_prop.add("class=\"header\"");
		table_data.add("dsnp");							table_prop.add("class=\"header\"");
		table_data.add("rna edit");						table_prop.add("class=\"header\"");
		table_data.add("Coding change");				table_prop.add("class=\"header\"");
		
		html.tableRow(table_data, table_prop);
		
	}
	
	
	public static ArrayList<String> getSNVsummary(EnsemblMaps map, SNPRecord s) {		
		
		if (AlignerInfo== null) {
			createAlignerInfo();
		}
	
		ArrayList<String> results = new ArrayList<String>();
		String chr = s.get_chromosome();
		if (chr.equalsIgnoreCase("m")) {
			chr = "MT";
		}

		ArrayList<Gene> ge = map.get_genes(chr, s.get_position());
		if (ge != null && ge.size() > 0) {
			ArrayList<Exon> ex = map.get_exons(chr, s.get_position());
			if (ex != null && ex.size() > 0) {
				//LB.debug("exons found inside :" + ex.size());
				results.addAll(SNP_Analysis.is_coding(LB, ex, chr, s.get_position(),
						s.get_snp_cannonical(), s.get_new_base()));
			} else {
				results.add("intron");
			}
			ArrayList<Exon> jx = map.get_junction_exons(chr, s.get_position());
			if (jx != null && jx.size() >0) {
				results.addAll(SNP_Analysis.is_junction(jx, chr));
			}
		} else {
			results.add("none");
		}
		return results;
	}
			
	public static ArrayList<String> getlibraries(SNPRecord s, int min_obs, int min_cov, float min_percent) {
		
		if (getSnvDescription == null) {
			createSnvDescriptionPS(min_obs, min_cov, min_percent);
		}
		if (libraryInfo == null) {
			createLibraryInfo();  			//also creates LibraryCancerInfo;
		}
		
		ArrayList<String> results = new ArrayList<String>();
		PSQLutils.ps_set_param(getSnvDescription, 1, s.get_id());
		ResultSet rs3 = PSQLutils.ps_get_resultset(getSnvDescription);

	//	int cancer_count = 0;
	//	int normal_count = 0;
		while (PSQLutils.do_next(rs3)) {
			int libID = PSQLutils.get_field_Integer(rs3, "library_id");
	/*		boolean cancer = libraryCancerInfo.get(libID);
			if (cancer) {
				cancer_count += 1; 
			} else {
				normal_count += 1;
			}*/
			int het = PSQLutils.get_field_Integer(rs3, "homozygous");
			results.add("\t" + PSQLutils.get_field_Integer(rs3, "variation_obs") +
					"\t" + PSQLutils.get_field_Integer(rs3, "coverage") +
					"\t" + libraryInfo.get(libID) +
					"\t" + AlignerInfo.get(PSQLutils.get_field_Integer(rs3, "aligner_id")) +
					"\t" + ((het == 1) ? "heterozygous" : ((het == 0)? "homozygous" :"uncalled") ));
		}			
		PSQLutils.close_resultset(rs3);	

		return results;
	}


	/**
	 * Used by Get_SNPs_by_id
	 * 
	 * Wrapper around process_snp_results_summary to work by id.
	 * @param snp_id
	 * @param map			EnsemblMaps object
	 * @param library_ids
 	 * @param min_percent
	 * @param min_obs
	 * @param min_cov
	 * @param percent_diff
	 * @param full 			FileOut for full snp report
	 * @param summary		FileOut for summary snp report
	 * @param max_normal_ratio
	 * @param html 			Html file for report
	 */
	
	public void process_snp_resultset_by_id(int snp_id, EnsemblMaps map,
			int[] library_ids, int min_obs, int min_cov, float min_percent,
			float max_normal_ratio, float percent_diff, FileOut full,
			FileOut summary, HTMLOut html) {
		
		if (get_snps_ps_byID == null) {
			create_get_snps_by_id ();
		}
		
		PSQLutils.ps_set_param(get_snps_ps_byID, 1, snp_id );
		ResultSet rs3 = PSQLutils.ps_get_resultset(get_snps_ps_byID);
		
		ArrayList<SNPRecord> snps = convertToSNPRecordArray(rs3);
		PSQLutils.close_resultset(rs3);
		process_snp_resultset_summary(snps, library_ids, map, min_obs, min_cov,
				min_percent, max_normal_ratio, percent_diff, full, summary,
				html);
	}
	
	
	
	private static double snpSigmoid4_30(double x) {
		double g = x*x*x*x;		//4th degree sigmoid curve, with .30 at the inflection point.
		return g/(0.0081 + g);  //0.0081 = .3^4 
	}
	
	private static double snpSigmoid3_8(double x) {
		double g = x*x*x;		//2nd degree sigmoid curve, with 8 at the inflection point.
		return g/(512 + g);     //512 = 8^3 
	}
	
	
	public double get_p_by_id(int snp_id) {
	
		String q = "select obs_id, coverage, variation_obs from observations where snp_id = " + snp_id;
		ResultSet rs = psqlu.select_statement(q);
		
		double P = 0;
		double n =1;
		while (PSQLutils.do_next(rs)) {

			int cov = PSQLutils.get_field_Integer(rs, "coverage");
			int var = PSQLutils.get_field_Integer(rs, "variation_obs");
			double pt = snpSigmoid4_30(((double)var)/cov)*snpSigmoid3_8(var); 
			P += pt;
			double nt = snpSigmoid3_8(var);
			n += nt;
		}
		PSQLutils.close_resultset(rs);
		//LB.debug("p value = " + (P/n));
		return P/n;		
	}
	

	
	/*
	 * From here on are the methods alirezak added to support his API's
	 */
	
	public static void Init(Log_Buffer logbuffer, PSQLutils psqlutils, Ensembl ens, String psqlfile, boolean extDB) {
		LB = logbuffer;	
		LB.Version("SNPs In Region Library", "$Revision: 3692 $");
		psqlu = psqlutils;
		sampleDB = extDB;
		psql_file = psqlfile;
		if (ens == null) {
			LB.warning("ensembl object must be initialized before using SNPsInRegion.");
		}

	}

	
	private static void createGetCancerNormalCountByObs() {
		String query = "select count(distinct(l.library_id)) from library as l, observations as o where o.snp_id = ? " +
				"and o.library_id = l.library_id and l.cancer = true";
		getCancerCountByObs = psqlu.ps_create(query);
		query = "select count(distinct(l.library_id)) from library as l, observations as o where o.snp_id = ? " +
				"and o.library_id = l.library_id and l.cancer = false";
		getNormalCountByObs = psqlu.ps_create(query);

	}	

	private static void createSnvDescriptionPS(int min_obs) {
		String q3 = "select a.variation_obs, a.coverage, a.library_id, a.aligner_id, a.homozygous "
				+ "from observations as a "
				+ "where a.snp_id = ?";
		if (min_obs > 1) {
			q3 = q3.concat(" and a.variation_obs >= " + min_obs);
		}
		getSnvDescription = psqlu.ps_create(q3);
	}	

	private static void createGetSNPIDbyPos() {
		String query = "select snp_id from snp where chromosome= ? and position = ? and observed = ?";
		getSNPIDbyPos = psqlu.ps_create(query);
	}	


	private static void create_get_snps_ps_q3(int[] library_ids, boolean drop_negative_quality){
		StringBuffer Query1 = new StringBuffer();
		Query1.append("select a.*, b.library_id from snp as a, " +
				"observations as b where a.chromosome = ? and library_id in (" 
				+ library_ids[0]);
		for (int x = 1; x < library_ids.length; x++) {
			Query1.append(", " + library_ids[x]);
		}
		Query1.append(") ");
		if (drop_negative_quality) {
			Query1.append("and quality >= 0 ");
		}	
		Query1.append(" and a.snp_id = b.snp_id and a.position between ? and ? ");
		get_snps_ps_q3 = psqlu.ps_create(Query1.toString());
	}

	
	// ESCA-JAVA0138:
	public Tuple<ArrayList<String>, ArrayList<String>> get_snps_by_chromosome(int[] library_ids, String chromosome,
			int min_obs, boolean drop_negative_quality, EnsemblMaps map) {
	
		//LB.debug("Getting snps by chromosome - make PS");
		if (get_snps_ps_chr == null) {
			if (library_ids == null) {
				LB.error ("Can not use this funcionality - looking for snps by chromosome without specifying library id.");
			} else {
				create_get_snps_ps_chr(library_ids, drop_negative_quality);
			}
		}
		PSQLutils.ps_set_param(get_snps_ps_chr, 1, chromosome );
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_snps_ps_chr);

		ArrayList<SNPRecord> snps = convertToSNPRecordArray(rs1);
		PSQLutils.close_resultset(rs1);
		
		Tuple<ArrayList<String>, ArrayList<String>> r = process_snp_resultset_summary(
				snps, library_ids, map, min_obs, 0);
		return r;	
	}
	
	
	// ESCA-JAVA0138:
	public static Tuple<ArrayList<String>, ArrayList<String>> get_snps(int[] library_ids, String chromosome,
			int start, int end, int min_obs, float min_percent,
			boolean drop_negative_quality,
			EnsemblMaps map) {

		if (get_snps_ps_q1 == null) {
			if (library_ids == null) {
				create_get_snps_ps_q1();
			} else {
				create_get_snps_ps_q1(library_ids, drop_negative_quality);
			}	
		}
		
		PSQLutils.ps_set_param(get_snps_ps_q1, 1, chromosome );
		PSQLutils.ps_set_param(get_snps_ps_q1, 2, start );
		PSQLutils.ps_set_param(get_snps_ps_q1, 3, end );
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_snps_ps_q1);
		
		if (get_snps_ps_q2 == null) {
			create_get_snps_ps_q2(min_obs, min_percent);
		}
		
		ArrayList<SNPRecord> snps = convertToSNPRecordArray(rs1);		
		//ArrayList<String> r = process_snp_resultset(rs1, exon_list);
		Tuple<ArrayList<String>, ArrayList<String>> r = process_snp_resultset_summary(
				snps, library_ids, map, min_obs, 0);
		
		PSQLutils.close_resultset(rs1);
		return r;	
	}
	


	// ESCA-JAVA0138:
	/**
	 * Method for processing result sets to provide both summary and full
	 * reports.
	 * 
	 * @param snps list of snps to provide the summary for.
	 * @param map EnsemblMaps object
	 * @param percent_diff
	 * @param min_obs_normal
	 * @param library_ids
	 * @return Two array lists, one with the summaries, one with the full result
	 *         set.
	 */
	private static Tuple<ArrayList<String>, ArrayList<String>> process_snp_resultset_summary(
			ArrayList<SNPRecord> snps, int[] library_ids,
			EnsemblMaps map,
			int min_obs_normal, float percent_diff) {
		ArrayList<SNP> t = new ArrayList<SNP>();
	
		if (getCancerNormalCount == null) {
			createGetCancerNormalCount();
		}
		if (!init_cnc_count) {
			get_max_cnc_counts();
		}
		if (library_ids != null && library_ids.length == 1 && getObsCovForLib == null) {
			createObsCovForLib();
		}
		
		
		int count = 1;
		for (SNPRecord s : snps) {		
		
			if (count % 1000 == 0 ){
				LB.debug(count +" snps processed");
				count ++;
			}
			PSQLutils.ps_set_param(getCancerNormalCount, 1, s.get_id());
			ResultSet cnc = PSQLutils.ps_get_resultset(getCancerNormalCount);
			PSQLutils.do_next(cnc);
			int c = PSQLutils.get_field_Integer(cnc, "cancer");
			int n = PSQLutils.get_field_Integer(cnc, "normal");
			PSQLutils.close_resultset(cnc);
			
			int var_obs = -1; 
			int coverage = -1;
			int homozygous = -1;
			int alignerId = -1;
			
			if (library_ids != null && library_ids.length == 1) {
				PSQLutils.ps_set_param(getObsCovForLib, 1, s.get_id());
				PSQLutils.ps_set_param(getObsCovForLib, 2, library_ids[0]);
				ResultSet rs3 = PSQLutils.ps_get_resultset(getObsCovForLib);
				while (PSQLutils.do_next(rs3)) {
					var_obs = PSQLutils.get_field_Integer(rs3, "variation_obs");
					coverage = PSQLutils.get_field_Integer(rs3, "coverage");
					homozygous = PSQLutils.get_field_Integer(rs3, "homozygous");
				    alignerId = PSQLutils.get_field_Integer(rs3, "aligner_id");
			
					if (percent_diff > 0) {
						float cancer_n = (float)c/cancer_lib_count;
						float normal_n = (float)n/normal_lib_count;
						float diff = cancer_n - normal_n;
						 // ESCA-JAVA0049: Ignore depth.
						 if ( diff > percent_diff) {							//if enriched in cancers
							SNP v = new SNP(s.get_chromosome(), s.get_position(), s.get_new_base(), s.get_snp_cannonical(),
									var_obs, coverage, 
									-1,			/*total*/
									-1, 		/*misc*/
									-1d,		/*quality*/
									homozygous,	/*hetrozygous*/				
									s.get_id(), c, n, alignerId);						
							t.add(v);
						}
					} else {
						SNP v = new SNP(s.get_chromosome(), s.get_position(), s.get_new_base(), s.get_snp_cannonical(),
								var_obs, coverage,
								-1,			/*total*/
								-1, 		/*misc*/
								-1d,		/*quality*/
								homozygous,	/*hetrozygous*/							
								s.get_id(), c, n, alignerId);
						t.add(v);
					}
				}
				PSQLutils.close_resultset(rs3);
			} else {
				SNP v = new SNP(s.get_chromosome(), s.get_position(), s.get_new_base(), s.get_snp_cannonical(),
						var_obs, coverage,
						-1,			/*total*/
						-1, 		/*misc*/
						-1d,		/*quality*/
						homozygous,	/*hetrozygous*/							
						s.get_id(), c, n, alignerId);
				t.add(v);
			}
		}
		
		return SNPsInRegion.getSNVDescriptions(map, t, min_obs_normal);		
	}
	
	
	// ESCA-JAVA0138:
	public ArrayList<String> get_snps_no_annotations(int[] library_ids, String chromosome,
			int start, int end, int min_obs, float min_percent,
			boolean drop_negative_quality) {
	
		if (get_snps_ps_q1 == null) {
			if (library_ids == null || library_ids.length < 1) {
				create_get_snps_ps_q1();
			}else {
				create_get_snps_ps_q1(library_ids, drop_negative_quality);
			}
		}

		PSQLutils.ps_set_param(get_snps_ps_q1, 1, chromosome );
		PSQLutils.ps_set_param(get_snps_ps_q1, 2, start );
		PSQLutils.ps_set_param(get_snps_ps_q1, 3, end );
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_snps_ps_q1);
		
		ArrayList<SNPRecord> snps = convertToSNPRecordArray(rs1);
		
		PSQLutils.close_resultset(rs1);
		
		if (get_snps_ps_q2 == null) {
			create_get_snps_ps_q2(min_obs, min_percent);
		}
		
		ArrayList<String> t = new ArrayList<String>();
		for (SNPRecord s : snps) {
		
			Tuple<Integer, Integer> cnc = getCancerNormalCount(s.get_id());
			int c = cnc.get_first();
			int n = cnc.get_second();
			
			int var_obs = -1; 
			int coverage = -1;
			int homozygous = -1;
			int alignerId = -1;
			
			if (library_ids != null && library_ids.length == 1) {
				PSQLutils.ps_set_param(getObsCovForLib, 1, s.get_id());
				PSQLutils.ps_set_param(getObsCovForLib, 2, library_ids[0]);
				ResultSet rs3 = PSQLutils.ps_get_resultset(getObsCovForLib);
				while (PSQLutils.do_next(rs3)) {
					var_obs = PSQLutils.get_field_Integer(rs3, "variation_obs");
					coverage = PSQLutils.get_field_Integer(rs3, "coverage");
					homozygous = PSQLutils.get_field_Integer(rs3, "homozygous");
					alignerId = PSQLutils.get_field_Integer(rs3, "aligner_id");
					//LB.debug("var = " + var_obs + "\tcoverage = " + coverage + "\talignerID = " + alignerId);
					//TODO: This will be a problem if the same set is input with more than one aligner_id in the databse;
				}
				PSQLutils.close_resultset(rs3);
			}
			
			
			SNP v = new SNP(s.get_chromosome(), s.get_position(), s.get_new_base(), s.get_snp_cannonical(),
					var_obs, coverage, 
					-1,			/*total*/
					-1, 		/*misc*/
					-1d,		/*quality*/
					homozygous,	/*hetrozygous*/				
					s.get_id(), c, n,
					alignerId );		/*aligner_id*/
			
			t.add(v.toString());			
			
			PSQLutils.ps_set_param(get_snps_ps_q2, 1, v.get_id());
			ResultSet rs2  = PSQLutils.ps_get_resultset(get_snps_ps_q2);
			
			while (PSQLutils.do_next(rs2)) {
				StringBuffer st = new StringBuffer();
				st.append("\t" + PSQLutils.get_field_String(rs2, "name"));
				st.append("\t\t" + PSQLutils.get_field_Integer(rs2, "variation_obs"));
				st.append("\t" + PSQLutils.get_field_Integer(rs2, "coverage"));
				st.append("\t" + (PSQLutils.get_field_Boolean(rs2, "cancer") ? "cancer" : "normal" ));  
				st.append("\t" + (PSQLutils.get_field_Boolean(rs2, "cell_line") ? "cell_line" : "tissue"));  
				st.append("\t" + PSQLutils.get_field_String(rs2, "cancer_type"));
				t.add(st.toString());
			}
			PSQLutils.close_resultset(rs2);
		}
		PSQLutils.close_resultset(rs1);
		return t;	
	}
	
	
	
	
	public static void create_is_in_normal_ps(int limit, int min_cov_normal, boolean drop_negative_quality) {
		StringBuffer ps = new StringBuffer();
		ps.append("select count(distinct z.name) from "
				+ "(select b.name from observations as a, library as b "
				+ "where a.library_id = b.library_id and b.cancer = false ");
		if (drop_negative_quality) {
			ps.append("and a.quality >= 0 ");
		}
		ps.append("and a.variation_obs >= " + min_cov_normal + " "
				+ "and a.snp_id = ?");
		
		if (limit > 0) {
			ps.append(" limit " + (limit * 2));
		}
		ps.append(") as z");
		ps_get_normal = psqlu.ps_create(ps.toString());
	}
	
	public static void create_is_in_library_ps(int[] library_ids, int limit, int min_cov_normal, boolean drop_negative_quality) {
		StringBuffer ps = new StringBuffer();
		ps.append("select count(library_id) from observations where snp_id = ? and library_id in ("+  library_ids[0]);
		for (int x = 1; x < library_ids.length; x++) {
			ps.append(", " + library_ids[x]);
		}
		ps.append(") ");		
		if (drop_negative_quality) {
			ps.append("and quality >= 0 ");
		}
		ps.append("and variation_obs >= " + min_cov_normal + " limit " + limit);
		ps_get_library = psqlu.ps_create(ps.toString());
	}
	
	
	
	
	private static void close_is_in_normal_ps() {
		PSQLutils.ps_close(ps_get_normal);
	}
	
	public static void close_is_in_library_ps() {
		PSQLutils.ps_close(ps_get_library);
	}
	
	
	
	public Tuple<ArrayList<String>, ArrayList<String>> get_cancer_snps(int[] libraries, 
			EnsemblMaps map, int dropNormals, int min_obs_normal) { // ALIREZA: needs attention, snpcancernormalcount is removed now
		
		//get things that are found in cancers
		ArrayList<String> summary = new ArrayList<String>();
		ArrayList<String> full = new ArrayList<String>();
		String q = null;
		if (libraries == null || libraries.length == 0) {
			q = "select * from snp as a, snpcancernormalcount as b where b.cancer > 0" +
					" and b.normal <= " + dropNormals + " and a.snp_id = b.snp_id";
		} else {
			StringBuffer tQ = new StringBuffer();
			tQ.append("select c.* from snp as c, snpcancernormalcount as a, observations as b" +
				" where a.snp_id = c.snp_id and a.cancer > 0");
				if (dropNormals > 0) {
					tQ.append(" and a.normal < " + dropNormals);
				}
				tQ.append(" and b.snp_id = a.snp_id and b.library_id in (");
			boolean first = true;
			for (int i : libraries) {
				if (!first) {
					tQ.append(", ");
				} else {
					first = false;
				}
				tQ.append(i);
			}
			tQ.append(")");
			q = tQ.toString();
		}
		 
		LB.debug("Get list of SNPs");
		ResultSet rsGetSNP = psqlu.select_statement(q);
		
		ArrayList<SNPRecord> snps = convertToSNPRecordArray(rsGetSNP);
		
		LB.debug("creating Prepared Statements");
		if (get_snps_ps_byID == null) {
			create_get_snps_by_id ();
		}
		LB.debug("Running Get Snp IDs.");
		
		Tuple<ArrayList<String>, ArrayList<String>> t = process_snp_resultset_summary(snps, 
				null, map, min_obs_normal, 0);
		
		full.addAll(t.get_first());
		summary.addAll(t.get_second());
		
		PSQLutils.close_resultset(rsGetSNP);
		
		return new Tuple<ArrayList<String>, ArrayList<String>>(full, summary);  			
	}
	

	
	// ESCA-JAVA0138:
	/**
	 * 
	 * Used by Get_all_cancer_SNPs_percentage
	 * 
	 * @param min_obs_normal	Minimum observations for calling a Variant
	 * @param min_obs_cancer	Minimim observations for references in other libraries
	 * @param min_percent		Minimum percent used for calling a Variant (not applied to other libraries.)
	 * @param library			which libraries to look in.
	 * @param percent_diff		a cutoff to use when assessing percent_diff
	 * @param map 				EnsemblMaps object
	 * @return Returns a list of strings corresponding to the output from the analysis.
	 */
	public Tuple<ArrayList<String>, ArrayList<String>> get_cancer_snps_pd(
			EnsemblMaps map, int min_obs_normal, int min_obs_cancer,
			float min_percent, String[] library, float percent_diff) { 
		
		int max_records = get_max_snpid();
		

		int[] library_ids = new int[library.length];
		for (int i = 0; i < library.length; i++) {
			library_ids[i] = psqlu.get_library_id(library[i]);
		}
		
		String Query1 = "";
		if (library.length < 1 || library[0].compareTo("all") == 0) {
			Query1 = "select c.chromosome, c.position, c.observed, c.canonical, z.snp_id " +
					"from (select distinct a.snp_id from observations as a, library as b " +
					"where a.library_id = b.library_id and b.cancer = true";
			if (min_obs_cancer > 1) {
				Query1 = Query1.concat(" and a.variation_obs >= " + min_obs_cancer);
			}
			if (min_percent > 0) {
				Query1 = Query1.concat(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent);
			}
			Query1 = Query1.concat(" and a.snp_id >= ? and a.snp_id <= ? ) " +
							"as z, snp as c where z.snp_id = c.snp_id");
			
		} else {
			Query1 = "select distinct a.snp_id, b.chromosome, b.position " +
					"from observations as a, snp as b " +
					"where a.snp_id = b.snp_id and ( a.library_id = " + library_ids[0];
			for (int i = 1; i < library.length; i++) {
				Query1 = Query1.concat(" or a.library_id = " + library_ids[i]);
			}
			Query1 = Query1.concat(" )"); 
			if (min_obs_cancer > 1) {
				Query1 = Query1.concat(" and a.variation_obs >= " + min_obs_cancer);
			}
			if (min_percent > 0) {
				Query1 = Query1.concat(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent);
			}		
			Query1 = Query1.concat(" and a.snp_id >= ? and a.snp_id <= ?");
		}
		Query1 = Query1.concat(" order by b.chromosome");
		
		//LB.debug(Query1);
		PreparedStatement psa = psqlu.ps_create(Query1);
		
		
		/*if (getCancerNormalCount == null) {			//commenting out - not sure that this is used.
			createGetCancerNormalCount();
		}*/
				
		int start = 1;
		int end = BATCH_SIZE;
		//int count = 0;
		//int count_passed = 0;
		
		ArrayList<String> standardOutput = new ArrayList<String>();
		ArrayList<String> summaryOutput = new ArrayList<String>();
		
		
		while (start < max_records) {
			
			PSQLutils.ps_set_param(psa, 1, start);
			if (end > max_records) {
				end = max_records;
			}
			PSQLutils.ps_set_param(psa, 2, end);
			//LB.debug("running: " + Query1 + " (with " + start + ", " + end + " )");
			LB.notice("Next batch - " + end );
			ResultSet rsa = PSQLutils.ps_get_resultset(psa);
			
			ArrayList<SNPRecord> snps = convertToSNPRecordArray(rsa);
			
			Tuple<ArrayList<String>, ArrayList<String>> t = process_snp_resultset_summary(
					snps, library_ids, map, min_obs_normal, percent_diff);
			standardOutput.addAll(t.get_first());
			summaryOutput.addAll(t.get_second());
			PSQLutils.close_resultset(rsa);	
			start = 1 + end;
			end += BATCH_SIZE;
		}
		PSQLutils.ps_close(psa);

		return new Tuple<ArrayList<String>, ArrayList<String>>(standardOutput, summaryOutput);
	}
	
	
	// ESCA-JAVA0138:
	/**
	 * Used by Get_snps_subtract_normals
	 * 
	 * @param min_obs
	 *            Minimum observations for calling a Variant
	 * @param min_percent
	 *            Minimum percent used for calling a Variant (not applied to
	 *            other libraries (normals).)
	 * @param samples
	 *            which libraries to look in.
	 * @param controls
	 *            which libraries to filter on
	 * @param transcripts
	 *            list of transcripts, from which to obtain coding information
	 * @param drop_normals
	 *           integer - number of normals to ignore.
	 * @param drop_negative_quality
	 *            default to true - turn to false for special queries where data
	 *            flagged with -1 quality is ok
	 * @param map 
	 * 				The EnsemblMaps object holding the exon/gene/transcr maps.
	 * @return returns an arraylist of string, which represent the output of the snp analysis.
	 * 
	 */
	public ArrayList<String> get_snps_subtract_normals(int min_obs,
			float min_percent, String[] samples, String[] controls, 
			String[] transcripts, EnsemblMaps map, int drop_normals,
			boolean drop_negative_quality) { 

		ArrayList<String> output = new ArrayList<String>();
		
		int[] samples_ids = new int[samples.length];
		int[] controls_ids = new int[controls.length];
		int[] transcripts_ids = null;
		if (transcripts != null && transcripts.length == samples.length) {
			transcripts_ids = new int[transcripts.length];
		}
		
		for (int x = 0; x < samples.length; x++) {
			samples_ids[x] = psqlu.get_library_id(samples[x]);
		}
		for (int x = 0; x < controls.length; x++) {
			controls_ids[x] = psqlu.get_library_id(controls[x]);
		}
		if (transcripts != null) {
			for (int x = 0; x < transcripts.length; x++) {
				transcripts_ids[x] = psqlu.get_library_id(transcripts[x]);
			}
		}
		
		
		StringBuffer samp = new StringBuffer("select distinct a.snp_id, b.chromosome from observations as a, snp as b " +
				"where a.snp_id = b.snp_id and a.library_id in (");
		boolean first_time = true;
		for (int i: samples_ids) {
			if (!first_time) {
				samp.append(", ");
			} else {
				first_time = false;
			}
			samp.append(String.valueOf(i));
		}
		samp.append(")");
		
		if (min_obs > 1) {
			samp.append(" and a.variation_obs >= " + min_obs); //min_obs
		}
		if (min_percent > 0) {
			samp.append(" and a.variation_obs/cast(a.coverage as float) >= " + min_percent);
		}	
		samp.append(" order by b.chromosome");
		
		
		LB.notice("Preparing Queries...");
		String q1 = "select " +
				"case when b.snp_id is not null then 'R' else cast(a.variation_obs as text) end as result " +
				"from observations as a left join (select * from observations where snp_id = ? and library_id = ? limit 1) as b " +
				"on (a.snp_id = b.snp_id) where a.snp_id = ? and a.library_id = ?";
		PreparedStatement s1 = psqlu.ps_create(q1);
		String q2 = "select variation_obs, coverage from observations where snp_id = ? and library_id = ?";
		PreparedStatement s2 = psqlu.ps_create(q2);
		
		create_is_in_normal_ps(drop_normals, 1, drop_negative_quality );
		create_get_snps_ps();
	
		LB.notice("Running Main Query...");
		ResultSet rs1 = psqlu.select_statement(samp.toString());
		LB.notice("Processing Results...");
		
		StringBuffer header = new StringBuffer();
		header.append("snp_id");
		for (int x = 0; x < samples_ids.length; x++) {
			header.append("\t" + samples[x]);
		}
		output.add(header.toString());
		LB.notice(header.toString());
	
		while (PSQLutils.do_next(rs1)) {
			int snp_id = PSQLutils.get_field_Integer(rs1, "snp_id");
			String[] columns  = new String[samples.length];
			
			boolean toprint = true;
			int count = 0;
			if (drop_normals > 0) {
				PSQLutils.ps_set_param(ps_get_normal, 1, snp_id);
				if (PSQLutils.ps_get_count(ps_get_normal) >= drop_normals) {	
					continue;							//this loop will drop any snp found in any normal with no threshold.
				}
			}
			for (int x = 0; x < samples_ids.length; x++) {
				PSQLutils.ps_set_param(s1, 1, snp_id);
				PSQLutils.ps_set_param(s1, 2, controls_ids[x]);
				PSQLutils.ps_set_param(s1, 3, snp_id);
				PSQLutils.ps_set_param(s1, 4, samples_ids[x]);
				ResultSet rs2 = PSQLutils.ps_get_resultset(s1);
				if (PSQLutils.do_next(rs2)) {
					columns[x] = PSQLutils.get_field_String(rs2, "result");
					if (columns[x].equals("R")) {
						//toprint = false;
					} else {
						count +=1;
					}
					
				} else {
					columns[x] = "N";
				}
				PSQLutils.close_resultset(rs2);
				
				if (transcripts_ids != null) {
					PSQLutils.ps_set_param(s2, 1, snp_id);
					PSQLutils.ps_set_param(s2, 2, transcripts_ids[x]);
					ResultSet rs3 = PSQLutils.ps_get_resultset(s2);
					if (PSQLutils.do_next(rs3)) {
						columns[x] = columns[x].concat("(" +
								PSQLutils.get_field_Integer(rs3, "variation_obs") + "/" +  
								PSQLutils.get_field_Integer(rs3, "coverage") + ")"); 
					}
					PSQLutils.close_resultset(rs3);
				}
			}
			
			
			if (toprint) {
				StringBuffer sb = new StringBuffer();
				sb.append(snp_id);
				for (String s : columns) {
					sb.append("\t"+ s);
				}
				sb.append("\t" + count);
				output.add(sb.toString());
				//LB.notice(sb.toString());
				
				SNP b = get_snv(snp_id);
				ArrayList<Exon> exons = map.get_exons(b.get_chromosome(), b.get_position());
				
				if (exons != null && exons.size() > 0) {
					ArrayList<String> summaries = SNP_Analysis.is_coding(LB, exons, b.get_chromosome(), b.get_position(), 
							b.get_snp_cannonical(), b.get_new_base());
					if (summaries.isEmpty()) {
						output.add(snv_header(b, "intron"));
						/*LB.notice(b.get_id() + "\t" + b.get_chromosome() + "\t"
								+ b.get_position() + "\t" + b.get_snp_cannonical() + ">>>"
								+ b.get_new_base() + "\t" + "intron");*/
						//LB.debug("writing intron");
					} else {
						output.add(snv_header(b, "exon"));
						/*LB.notice(b.get_id() + "\t" + b.get_chromosome() + "\t"
								+ b.get_position() + "\t" + b.get_snp_cannonical() + ">>>"
								+ b.get_new_base() + "\t" + "exon");*/
						//LB.debug("writing exon");
						 // ESCA-JAVA0049:  ignore depth warning.
						for (String str : summaries) {
							output.add("\t" + str);
							/*LB.notice("\t" + str);*/
						}
					}
					summaries.clear();
				} else {
					//LB.debug("writing none");
					output.add(snv_header(b, "none"));
					/*LB.notice(b.get_id() + "\t" + b.get_chromosome() + "\t"
							+ b.get_position() + "\t" + b.get_snp_cannonical() + ">>>"
							+ b.get_new_base() + "\t" + "none");*/
				}
				ArrayList<String> annot = get_annotations(snp_id);
				for ( String a : annot) {
					output.add(a);
					/*LB.notice(a);*/
				}
			}
		}
		close_snps_ps();
		close_is_in_normal_ps();
		PSQLutils.close_resultset(rs1);
		PSQLutils.ps_close(s1);
		return output;
	}
	
	
	// ESCA-JAVA0138:
	/**
	 * Used by IdentifyOverlaps
	 * 
	 * 
	 * The code looks for compound heterozygous mutations in two siblings with
	 * no other family member information.
	 * 
	 * @param output_path
	 * 				Location to which all of the files should be written.
	 * @param map 
	 * 				The ensembl map objects.
	 * @param min_percent
	 * @param drop_normals
	 * @param min_obs
	 * @param drop_negative_quality
	 * @param libraries_filter
	 * @param libraries_dataset
	 * 
	 */
	public static /* ArrayList<SNV> */void get_common_snps(
			EnsemblMaps map,
			String[] libraries_dataset, String[] libraries_filter,
			int min_obs, float min_percent, String output_path,
			int drop_normals, boolean drop_negative_quality) { 
		
		int[] drop_lib_ids = null;
		int[] datset_ids = null;
		
		boolean drop_libs = false;
		if (libraries_filter != null ) {
			drop_lib_ids = new int[libraries_filter.length];
			drop_libs = true;
			for (int i= 0 ; i <libraries_filter.length; i++) {
				drop_lib_ids[i] = psqlu.get_library_id(libraries_filter[i]);
			}
		}
		
		datset_ids = new int[libraries_dataset.length];
		for (int i= 0 ; i <libraries_dataset.length; i++) {
			datset_ids[i] = psqlu.get_library_id(libraries_dataset[i]);
		}
		
		String query_dataset = "select distinct snp_id from observations where library_id = ?"
				+ " and variation_obs >= " + min_obs
				+ " and variation_obs/cast(coverage as float) >= " + min_percent;

		PreparedStatement ps_ds = psqlu.ps_create(query_dataset);
		TreeNode root = new TreeNode("R");
		
		LB.debug("phase1 - building tree");
		long start = System.currentTimeMillis();
		int depth = 0;
		for (int i : datset_ids ) {
			HashSet<Integer> current_list = new HashSet<Integer>();

			PSQLutils.ps_set_param(ps_ds, 1, i);
			ResultSet rsa = PSQLutils.ps_get_resultset(ps_ds);

			int count = 0;
			while (PSQLutils.do_next(rsa)) {
				count++;
				current_list.add(PSQLutils.get_field_Integer(rsa, 1));
			}
			PSQLutils.close_resultset(rsa);
			
			if (depth == 0 ) {
				root.moveto_node_yes().AddBatch(current_list.toArray(new Integer[current_list.size()]));
			} else {
				ArrayList<TreeNode> nlist = get_all_nodes_at_depth(root, depth);
				for (TreeNode tn : nlist) {
					Integer[] snp_list = current_list.toArray(new Integer[current_list.size()]);
					for (int snp : snp_list) {
						if (tn.contains(snp)) {
							tn.Move_to_yes(snp);
						}
					}
					tn.pushdown_to_no();
				}
				TreeNode allN = get_all_no_node(root, depth);
				allN.AddBatch(current_list.toArray(new Integer[current_list.size()]));
			}
			depth += 1; 			//visit all nodes @ depth = depth
		}

		
			
		ArrayList<TreeNode> nlist = get_all_nodes_at_depth(root, datset_ids.length);
		LB.notice("Before Filtering:");
		for (TreeNode tn : nlist) {
			String descr = translate_flags(tn.get_flags(), libraries_dataset);
			LB.notice("\tIn " + descr + " :\t" + tn.get_values_size());
		}
			
		/*  filtering code */
		if (drop_lib_ids != null) {
			create_is_in_library_ps(drop_lib_ids, 1, min_obs, drop_negative_quality);
		}
		create_is_in_normal_ps(drop_normals, 1, drop_negative_quality );
		create_get_snps_ps();

		
		LB.debug("Processing took " + (System.currentTimeMillis()-start)/1000 + " seconds.");	
		/*TreeNode.Tree_Status(root);*/			//debugging code - now disabled in TreeNode
		
		LB.debug("phase2 - filtering");
		HashMap<String, Integer> post_filter = new HashMap<String, Integer>();
		nlist = get_all_nodes_at_depth(root, datset_ids.length);
		for (TreeNode tn : nlist) {
			String descr = translate_flags(tn.get_flags(), libraries_dataset);
			HashSet<Integer> t = tn.get_hashset_values();
			ArrayList<SNP> snvs_list = do_filtering (t, drop_normals, drop_libs);
			post_filter.put(descr, snvs_list.size());
			
			SNP[] temp_snv = snvs_list.toArray(new SNP[snvs_list.size()]);
			Arrays.sort(temp_snv);
			snvs_list = new ArrayList<SNP>(Arrays.asList(temp_snv));
			descr = descr.replaceAll(" ", "_");
			FileOut fo = new FileOut(LB, output_path + descr + ".rpt" , false);
			FileOut so = new FileOut(LB, output_path + descr + ".summary" , false);
			LB.debug("printing out to " + descr + "  - number of snvs: " + snvs_list.size());
			Tuple<ArrayList<String>, ArrayList<String>> sw = SNPsInRegion.getSNVDescriptions(map,
					snvs_list, min_obs);
			ArrayList<String> data = sw.get_first();
			for (String s: data) {
				fo.writeln(s);
			}
			data = sw.get_second();
			for (String s: data) {
				so.writeln(s);
			}
			fo.close();
			so.close();
		}
		
		LB.notice("After Filtering:");
		Set<String> t = post_filter.keySet();
		for (String s : t) {
			LB.notice("\tIn " + s + " :\t" + post_filter.get(s));
		}
		
	}
	
	
	
	public static Tuple<ArrayList<String>,ArrayList<String>> getSNVDescriptions(
			EnsemblMaps map,
			ArrayList<SNP> t, int min_obs ) {		

		ArrayList<String> standardOutput = new ArrayList<String>();
		ArrayList<String> summaryOutput = new ArrayList<String>();
		
		if (getSnvDescription == null) {
			createSnvDescriptionPS(min_obs);
		}
		
		if (libraryInfo == null) {
			createLibraryInfo();
		}
		
		if (AlignerInfo== null) {
			createAlignerInfo();
		}

		SNP[] to_print = t.toArray( new SNP[t.size()]);
		t.clear();
		Arrays.sort(to_print);
		
		int last_id = -1;
		HashSet<String> sequence = new HashSet<String>();
		StringBuffer Last_info = new StringBuffer();
		StringBuffer transcripts = new StringBuffer();
		for (SNP s: to_print) {
			StringBuffer soline = new StringBuffer();
			
			soline.append(s.get_id() + "\t" +
					s.get_chromosome() + "\t" +
					s.get_position() + "\t" +
					s.get_snp_cannonical() + "\t"  +
					s.get_new_base() + "\t" +
					s.get_coverage_snp() + "\t"  +
					s.get_coverage_ref() + "\t" +
					((s.get_hetrozygous() == 1) ? "heterozygous" : ((s.get_hetrozygous() == 0)? "homozygous" :"uncalled") ) 
					+ "\t" +
					AlignerInfo.get(s.get_aligner_id()) + "\t"
					);
			String chr = s.get_chromosome();
			if (chr.equalsIgnoreCase("m")) {
				chr = "MT";
			}
			if (s.get_id() == last_id) {
				for (String st : sequence) {
					summaryOutput.add(soline.toString() + "\t" + Last_info.toString() + "\t" + st + "\t" + transcripts.toString());
				}
				continue;
			} else {
				sequence.clear();
				transcripts = new StringBuffer();
				Last_info = new StringBuffer();
			}
			
		
			ArrayList<Gene> ge = map.get_genes(chr, s.get_position());			
			if (ge != null && ge.size() > 0) {
				ArrayList<Exon> ex = map.get_exons(chr, s.get_position());
				if (ex != null && ex.size() > 0) {
					//LB.debug("exons found inside :" + ex.size());
					ArrayList<String> summaries = SNP_Analysis.is_coding(LB, ex, chr, s.get_position(),
							s.get_snp_cannonical(), s.get_new_base());
					if (summaries.isEmpty()) {
						//LB.debug("writing non-coding");
						standardOutput.add(s.get_id() + "\t" + s.get_chromosome() + "\t" + s.get_position() + "\t" + "non-coding");
						Last_info.append("non-coding" + "\t");						
					} else {
						standardOutput.add(s.get_id() + "\t" + s.get_chromosome() + "\t" + s.get_position() + "\t" + "exon");
						//	LB.debug("writing exon");
						boolean first = true;
						for (String str : summaries) {
							//LB.debug(str);							
							standardOutput.add("\t" + str);
							if (str.contains("ns")) {
								if (first) {
									Last_info.append("non-synonymous" + "\t");
								}
								first = false;
								String[] tr = str.split("\t");
								if (transcripts.length() != 0) {
									transcripts.append(":");
								}
								transcripts.append(tr[6]);
								if (!sequence.contains(tr[7] + "\t" + tr[8] + "\t" + tr[9])) {
									sequence.add(tr[7] + "\t" + tr[8] + "\t" + tr[9]);
								}
							}
						}
					}
					summaries.clear();
				} else {
					standardOutput.add(s.get_id() + "\t" + s.get_chromosome() + "\t" + s.get_position() + "\t" + "intron");
					Last_info.append("intron" + "\t");
					//	LB.debug("writing intron");
				}
			} else {
				//LB.debug("writing none");
				standardOutput.add(s.get_id() + "\t" + s.get_chromosome() + "\t" + s.get_position() + "\t" + "none");
				Last_info.append("none" + "\t");
			}
			PSQLutils.ps_set_param(getSnvDescription, 1, s.get_id());
			ResultSet rs3 = PSQLutils.ps_get_resultset(getSnvDescription);
		
			int cancer_count = 0;
			int normal_count = 0;
			while (PSQLutils.do_next(rs3)) {
				int libID = PSQLutils.get_field_Integer(rs3, "library_id");
				boolean cancer = libraryCancerInfo.get(libID);
				if (cancer) {
					cancer_count += 1; 
				} else {
					normal_count += 1;
				}
				int het = PSQLutils.get_field_Integer(rs3, "homozygous");
				standardOutput.add("\t" + PSQLutils.get_field_Integer(rs3, "variation_obs") +
						"\t" + PSQLutils.get_field_Integer(rs3, "coverage") +
						"\t" + libraryInfo.get(libID) +
						"\t" + AlignerInfo.get(PSQLutils.get_field_Integer(rs3, "aligner_id")) +
						"\t" + ((het == 1) ? "heterozygous" : ((het == 0)? "homozygous" :"uncalled") ));
			}			
			PSQLutils.close_resultset(rs3);	
			ArrayList<String> annot = get_annotations(s.get_id());
			boolean dbsnp = false;
			for ( String a : annot) {
				standardOutput.add(a);
				if (a.contains("dbsnp")) {
					dbsnp = true;
				}
			}
			if (dbsnp) {
				Last_info.append("dbsnp\t");
			} else {
				Last_info.append("nds\t");
			}
			Last_info.append(cancer_count + "\t" + normal_count);
			for (String st : sequence) {
		    	summaryOutput.add(soline.toString() + "\t" + Last_info.toString() + "\t" + st + "\t" + transcripts.toString());  
		    }	
			last_id = s.get_id();
		}
		return new Tuple<ArrayList<String>, ArrayList<String>>(standardOutput, summaryOutput);
	}

	
	/**
	 * Used by Get_SNPs_by_id
	 * 
	 * Wrapper around process_snp_results_summary to work by id.
	 * @param snp_id
	 * @param map			EnsemblMaps object
	 * @param library_ids
	 * @return An Arraylist of Strings representing the output for this snpid
	 */
	
	public Tuple<ArrayList<String>, ArrayList<String>> process_snp_resultset_by_id(int snp_id,
			EnsemblMaps map, int[] library_ids) {
		
		if (get_snps_ps_byID == null) {
			create_get_snps_by_id ();
		}
		
		PSQLutils.ps_set_param(get_snps_ps_byID, 1, snp_id );
		ResultSet rs3 = PSQLutils.ps_get_resultset(get_snps_ps_byID);
		
		ArrayList<SNPRecord> snps = convertToSNPRecordArray(rs3);
		PSQLutils.close_resultset(rs3);
		
		Tuple<ArrayList<String>, ArrayList<String>> t = process_snp_resultset_summary(snps, library_ids, map, 0, 0);

		return t;
	}
	
	
	
	
	//my methods
	private static void create_get_snps_by_lib_name_ps(){
		//obs_id   | library_id | snp_id | coverage | canonical_obs | variation_obs | quality | homozygous | aligner_id | pipeline_ver | comment | date_stamp
		//snp_id   | chromosome | position | canonical | observed
		String query = "select a.snp_id, a.chromosome, a.position, a.canonical, " +
				"a.observed, b.library_id, b.canonical_obs, b.variation_obs, b.aligner_id, b.homozygous " +
				"from snp as a, observations as b, library as c " +
				"where a.snp_id = b.snp_id and b.library_id = c.library_id " +
				"and c.name = ?"; 
		get_snps_by_lib_name_ps = psqlu.ps_create(query);
	}


	public static ArrayList<SNP> getSNPsByLibName(String libName) {
		
		if (get_snps_by_lib_name_ps == null) {
			create_get_snps_by_lib_name_ps();
		}
		PSQLutils.ps_set_param(get_snps_by_lib_name_ps , 1, libName);
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_snps_by_lib_name_ps );		
		ArrayList<SNP> s = process_snps_resultset(rs1);
		PSQLutils.close_resultset(rs1);
		return s;
	}

	private static ArrayList<SNP> process_snps_resultset(ResultSet rs1) {
		ArrayList<SNP> s = new ArrayList<SNP>();
		//SNP(String chr, int pos, char alt, char cannon, int obs_snp, int obs_ref, int total,
			//	int misc, double quality, int hetrozygous, int id, int cancer_count, int normal_count, int aligner_id) {
			
		while (PSQLutils.do_next(rs1)) {
			s.add(new SNP(
					PSQLutils.get_field_String(rs1, "chromosome"),
					PSQLutils.get_field_Integer(rs1, "position"),
					PSQLutils.get_field_String(rs1, "observed").charAt(0),
					PSQLutils.get_field_String(rs1, "canonical").charAt(0),
					PSQLutils.get_field_Integer(rs1, "variation_obs"),
					PSQLutils.get_field_Integer(rs1, "canonical_obs"),
					PSQLutils.get_field_Integer(rs1, "variation_obs") + PSQLutils.get_field_Integer(rs1, "canonical_obs"),
					0, //misc
					0.0, //quality
					PSQLutils.get_field_Integer(rs1, "homozygous"),
					PSQLutils.get_field_Integer(rs1, "snp_id"),
					0, //cancer_count
					0, //normal_count
					PSQLutils.get_field_Integer(rs1, "aligner_id")) );
		}
		return s;
	}

	static final Comparator<SNP> SNP_ORDER =
		new Comparator<SNP>() {
		public int compare(SNP s1, SNP s2) {
			int c = s1.get_chromosome().compareTo(s2.get_chromosome());
			if (c != 0) {
				return c;
				
			} else {
				int cc = s1.get_position() - s2.get_position();
				if (cc != 0) {
					return cc;
				}
				return  s1.get_new_base() - s2.get_new_base(); 
			}
		}
	};


	public static ArrayList<SNP> SNPSetDiff(ArrayList<SNP> setA,
			ArrayList<SNP> setB) {
		Collections.sort(setB, SNP_ORDER);
		ArrayList <SNP> res = new ArrayList <SNP> (); 
		for (SNP s: setA) {
			if (!snpExists(s, setB)) {
				res.add(s);
			}
		}
		Collections.sort(res, SNP_ORDER);
		return res;
	}
	
	private static boolean snpExists(SNP s, ArrayList<SNP> list) {
		int top = 0;
		int bot = list.size() - 1;
		while (top <= bot) {
			int mid = (top + bot) / 2;
			int c = SNP_ORDER.compare(s, list.get(mid));
			if (c == 0) {
				return true;
			}
			if (c > 0) {
				top = mid + 1;
			} else {
				bot = mid - 1;
			}
		}
		return false;
	}

	public static ArrayList<SNP> setCancerNormalCount(ArrayList<SNP> snpList) {

		if (getCancerNormalCount == null) {
			createGetCancerNormalCount();
		}

		for (int i=0; i<snpList.size(); i++) {		
			SNP s = snpList.get(i);
			if (s.get_id() < 0){
				continue;
			}
			PSQLutils.ps_set_param(getCancerNormalCount, 1, s.get_id());
			ResultSet cnc = PSQLutils.ps_get_resultset(getCancerNormalCount);
			PSQLutils.do_next(cnc);
			int c = PSQLutils.get_field_Integer(cnc, "cancer");
			int n = PSQLutils.get_field_Integer(cnc, "normal");
			s.set_cancer_count(c);
			s.set_normal_count(n);
			PSQLutils.close_resultset(cnc);
			snpList.set(i, s);
		}

		return snpList;
	}

	/**
	 * setting the cancer/normal count without querying the cancrnormalcount table.
	 * @param snpList
	 */
	public static void setCancerNormalCountByObs(ArrayList<SNP> snpList) {

		if (getCancerNormalCount == null) {
			createGetCancerNormalCount();
		}

		for (int i=0; i<snpList.size(); i++) {		
			SNP s=snpList.get(i);
			Tuple <Integer, Integer> cnc = getCancerNormalCountByObs(s);
			s.set_cancer_count(cnc.get_first());
			s.set_normal_count(cnc.get_second());
			snpList.set(i, s);
		}

	}

	/**
	 * returns the cancer normal count from the snp id 
	 * @param snpId
	 * @return
	 */
	public static Tuple <Integer, Integer> getCancerNormalCountByObs(int snpId){

		if (getCancerCountByObs == null || getNormalCountByObs == null ) {
			createGetCancerNormalCountByObs();
		}
		
		PSQLutils.ps_set_param(getCancerCountByObs, 1, snpId);
		ResultSet cnc = PSQLutils.ps_get_resultset(getCancerCountByObs);
		PSQLutils.do_next(cnc);
		int c = PSQLutils.get_field_Integer(cnc, 1);
		PSQLutils.close_resultset(cnc);
		PSQLutils.ps_set_param(getNormalCountByObs, 1, snpId);
		cnc = PSQLutils.ps_get_resultset(getNormalCountByObs);
		PSQLutils.do_next(cnc);
		int n = PSQLutils.get_field_Integer(cnc, 1);

		return new Tuple <Integer, Integer> (c, n);
	}

	/**
	 * returns the cancer normal count from the coordinates of the snp
	 * @param s
	 * @return
	 */
	public static Tuple <Integer, Integer> getCancerNormalCountByObs(SNP s){
		if (s.get_id() < 0){
			s.set_id(getSNPIdByPos(s));
		}
		Tuple <Integer, Integer> cnc = getCancerNormalCountByObs(s.get_id());
		s.set_cancer_count(cnc.get_first());
		s.set_normal_count(cnc.get_second());
		return cnc;
	}
	
	public static ArrayList<SNPAnnotationRecord> getSNPsAnnotationRecords(Log_Buffer LB, ArrayList<SNP> snpList, 
			EnsemblMaps map){
		ArrayList<SNPAnnotationRecord> results  = new ArrayList<SNPAnnotationRecord>();
		for (SNP s : snpList) {
			results.add(getSingleSNPAnnotationRecord(LB, s, map));		
		}
		return results;
	}
	
	/**
	 * returns the transcripts including the snp and whether the snp is synonomous for the transcript or not
	 * @param LB
	 * @param snp
	 * @param overlapExons list of exons overlapping the snp
	 * @return
	 */
	@SuppressWarnings("unchecked")
	public static Tuple <ArrayList <String>, ArrayList <Boolean>> 
					getSNPTranscriptsWithSynTags(Log_Buffer LB, ArrayList<Exon> overlapExons, SNP snp) {
		//ArrayList<Transcript> transcripts = map.get_transcripts(snp.get_chromosome(), snp.get_position());
		if (overlapExons == null || overlapExons.size() == 0) {
			return null;
		}
		ArrayList<Transcript> transcripts = new ArrayList <Transcript> ();
		for (Exon ee: overlapExons) {
			transcripts.addAll(ee.getTranscripts());
		}
		ArrayList <String> resTrans = new ArrayList <String> (); 
		ArrayList <Boolean> resSynFlag = new ArrayList <Boolean> ();
		
		if (transcripts.size() == 0) {
			return null;
		}
		//LB.debug("2 exons:" + overlapExons.size());
		//LB.debug("2 trans:" + transcripts.size());
		
		final int TEN = 10;
		int position = snp.get_position();
		char alt = snp.get_new_base();
		char canonical = snp.get_snp_cannonical();
		
		for (Transcript t : transcripts ) {
			String Accession = t.getAccessionID();
			
			StringBuffer NewTranscript = new StringBuffer();
			// ESCA-JAVA0269: This variable is actually used, it just isn't recognized by the Enerjy interface.
			StringBuffer OldTranscript = new StringBuffer();
			StringBuffer Mod_Exon = new StringBuffer();
			Translation t_translation = t.getTranslation();

			// ESCA-JAVA0049:
			List<Exon> exons_in_transc = t.getExons(); // get Exons for transcript
			for (Exon e : exons_in_transc) {
				Sequence exon_seq = e.getSequence();
				Location el = e.getLocation(); // get start and end of exon
				int strand = el.getStrand();
				String exon_baseSeq = exon_seq.getString();
				OldTranscript.append(exon_baseSeq);
				Mod_Exon = new StringBuffer(exon_baseSeq);
				int exon_start = el.getStart();
				int exon_end = el.getEnd();

				if (position >= exon_start && position <= exon_end) {
					int pos_in_exon = 0;
					if (strand == -1) { // get relative position
						pos_in_exon = (exon_end - position);
						Mod_Exon.setCharAt(pos_in_exon, Utilities.Flip_Base(alt));
					} else {
						pos_in_exon = (position - exon_start);
						Mod_Exon.setCharAt(pos_in_exon, alt);
					}
					if (strand == 1 && canonical != exon_baseSeq.charAt(pos_in_exon)) {
						LB.warning("canonical not matching: can:" + canonical
								+ " mod_exon " + exon_baseSeq.charAt(pos_in_exon) + " strand: " + strand);
						LB.warning("Mod_Exon: " + exon_baseSeq.substring(
								 (pos_in_exon - TEN < 0) ? 0 : pos_in_exon-TEN,
								 (pos_in_exon + TEN >= exon_baseSeq.length()) ? exon_baseSeq.length() : pos_in_exon + TEN ));
					} else if (strand == -1 && canonical != Utilities.Flip_Base(exon_baseSeq.charAt(pos_in_exon))) {
						LB.warning("canonical not matching: can:" + canonical
								+ " mod_exon " + Utilities.Flip_Base(exon_baseSeq.charAt(pos_in_exon)) + " strand: " + strand);
						LB.warning("Mod_Exon: " + exon_baseSeq.substring(
								 (pos_in_exon - TEN < 0) ? 0 : pos_in_exon-TEN,
								 (pos_in_exon + TEN >= exon_baseSeq.length()) ? exon_baseSeq.length() : pos_in_exon + TEN ));
					}
				}
				NewTranscript.append(Mod_Exon);
			}
			if (t_translation != null) { // so long as this is actually a
											// coding exon, we'll process it
				String codingDNA = t_translation.getSequence().getString();
				// codingDNA is the coding part of the transcript
				codingDNA = Utilities.remove_spurious_Ns(codingDNA, "human");
				codingDNA = Utilities.remove_all_Xs(codingDNA);

				String peptide = t_translation.getPeptide();

				int index_start = OldTranscript.indexOf(codingDNA);
				int index_end = index_start + (codingDNA.length() - 1);
				if (index_start  < 0 || index_end < 0) {
					LB.error("Skipping transcript with index < 0");
					LB.error("index_start: " + index_start + "\tindex_end: "
							+ index_end + "\tMod_exon length: "
							+ Mod_Exon.length());
					continue;
				}
				String Mod_peptide = SequenceUtil.dna2protein(NewTranscript
						.substring(index_start, index_end - 1), true);
			//	codingDNA = Utilities.remove_spurious_Ns(codingDNA, "human");
				peptide = Utilities.remove_all_Xs(peptide);
				Mod_peptide = Utilities.remove_all_Xs(Mod_peptide);
				if (index_start == -1) {
					LB.warning("Can't find sequence in transcript: "
							+ Accession + " Error!");
					LB.warning("NewTranscript: " + NewTranscript);
					LB.warning("OldTranscript: " + OldTranscript);
					LB.warning("codingDNA:     " + codingDNA);
				} else {
					resTrans.add(Accession);
					resSynFlag.add(isSynonomousTranscripts(LB, 
							Mod_peptide, peptide, NewTranscript.toString(), 
							index_start, index_end));					
				}
			}
		}
		if (resTrans.size() == 0) {
			return null;
		}
		return new Tuple <ArrayList <String>, ArrayList <Boolean>> (resTrans, resSynFlag);	
	}
	
	public static boolean isSynonomousTranscripts(Log_Buffer LB, String Mod_peptide,
			String peptide, String mod_dna_string, int index_start, int index_end) {
		
		peptide = Utilities.remove_trailing_Xs(peptide);
		
		if (peptide.length() == 0){
			return true; //not sure about this.
		}
		if (peptide.charAt(peptide.length() -1) == 'U') {
			peptide = peptide.substring(0, peptide.length() -1);
		}
		
		Mod_peptide = Utilities.incorporate_Us(peptide, Mod_peptide);

		/*check if the SNP causes a protein coding change*/
		 // ESCA-JAVA0049:
		
		if (Mod_peptide.equals(peptide)) {
			return true;
		} else if (peptide.length() == Mod_peptide.length()) {
			boolean shifted = false;
			for (int pp = 0; pp < Mod_peptide.length(); pp++) {
				if (Mod_peptide.charAt(pp) != peptide.charAt(pp)) {	
					if (pp == 0  && peptide.charAt(pp) != 'M' && !shifted) {	
						// ESCA-JAVA0119:
						String New_peptide = try_shifts(Mod_peptide, peptide, mod_dna_string, index_start, index_end);
						shifted = true;
						if (New_peptide == null)
						{
							break;
						} else if ( ! New_peptide.equals(Mod_peptide)) {
							if (New_peptide.length() > Mod_peptide.length()) {	//do not allow bug from earlier affect the protein
																				//after performing a shift. eg. Constrain the length
								New_peptide = New_peptide.substring(0, Mod_peptide.length());
							}
							Mod_peptide = New_peptide;
							pp--;										// restart the loop.
							continue;
						}
					}
					if (pp == Mod_peptide.length() -1 && Mod_peptide.charAt(pp) == 'X')     {
						//if final codon is lacking 3 bases, an X is produced - it's not a valid change.
						continue;
					}
					
					return false;
					
				}
			}
		} else if (peptide.length() > Mod_peptide.length()){
			
			if (peptide.length() == Mod_peptide.length() + 1) {			
				peptide = peptide.substring(0, Mod_peptide.length());
				
			} else {
				LB.warning("Truncating protein  from ensembl length of " 
					+ peptide.length() + " to calculated length of " + Mod_peptide.length());
				peptide = peptide.substring(0, Mod_peptide.length());
			}
			//recursively try to compare transcripts again.

			return isSynonomousTranscripts(LB, Mod_peptide, peptide, mod_dna_string, index_start, index_end);
		} else if (Mod_peptide.length() == peptide.length() +1) {
			Mod_peptide = Mod_peptide.substring(0, peptide.length());
			
			//recursively try to compare transcripts again. 
			return isSynonomousTranscripts(LB, Mod_peptide, peptide, mod_dna_string, index_start, index_end);
		
		
		} else {
			LB.warning("Did not know how to handle protein");
			LB.warning("Peptide: " + peptide);
			LB.warning("Modified:" + Mod_peptide);			
		}
		
		return false;
	}

	private static String try_shifts(String Mod_peptide, String peptide, String Mod_DNA_seq, int index_start, int index_end) {
		int k = Utils.min2(5, Mod_peptide.length());
		k = Utils.min2(k, peptide.length());
		if (how_many_char_match(Mod_peptide.substring(0, k), peptide.substring(0, k)) < 3 ) {
			
			final float MIN_SHIFT_ACCEPT = 0.8f;
			
			String Shift1 = SequenceUtil.dna2protein(Mod_DNA_seq.substring(index_start+1, index_end ), true);
			String Shift2 = SequenceUtil.dna2protein(Mod_DNA_seq.substring(index_start+2, index_end + 1), true);
			
			if ((double)how_many_char_match(peptide, Shift1)/peptide.length() > MIN_SHIFT_ACCEPT) {
				return Shift1;
			}
			
			if ((double)how_many_char_match(peptide, Shift2)/peptide.length() > MIN_SHIFT_ACCEPT) {
				return Shift2;
			}
			
			return null;
			
		} else {
			return Mod_peptide;
		}
	}

	private static int how_many_char_match(String a, String b) {
		int matching =0;
		for (int i = 0; i < Utils.min2(a.length(), b.length()); i++) {
			if (a.charAt(i) == b.charAt(i)) {
				matching += 1;
			}
		}
		return matching;
	}
	
	
	public static SNPAnnotationRecord getSingleSNPAnnotationRecord(Log_Buffer LB, SNPObsRecord s, 
			EnsemblMaps map){
		SNP snp = new SNP(s.getChromosome(), s.getPosition(), s.getAlternative(),s.getCannonical(), 
				s.getVariationObs(), s.getCanonicalObs(), s.getVariationObs() + s.getCanonicalObs(), 
				-1,-1,-1, s.get_id(), s.getCancerObs(), s.getNormalObs(), -1);
		SNPAnnotationRecord annot = getGeneOverlappingSNPInfo(LB, snp, map);
		return annot;
	}

	public static SNPAnnotationRecord getSingleSNPAnnotationRecord(Log_Buffer LB, SNP s, 
			EnsemblMaps map){
		SNPAnnotationRecord annot = getGeneOverlappingSNPInfo(LB, s, map);
		return annot;
	}
	
	private static SNPAnnotationRecord getGeneOverlappingSNPInfo(Log_Buffer LB, SNP s, EnsemblMaps map) {
		ArrayList<Exon> overlapExons = map.get_exons(s.get_chromosome(), s.get_position());
		ArrayList<Gene> overlapGenes = map.get_genes(s.get_chromosome(), s.get_position());
		ArrayList <String> geneIds = new ArrayList <String >();
		ArrayList <String> exonIds = new ArrayList <String >();

		HashSet <String> gIds = new HashSet <String >();
		HashSet <String> eIds = new HashSet <String >();
		Tuple <ArrayList <String>, ArrayList <Boolean>> transcripts = getSNPTranscriptsWithSynTags(LB, overlapExons, s);

		boolean syn = true;
		ArrayList <String> trans = null;
		ArrayList <Boolean> tags = null;
		//if there is at least one transcript for which the snp is not syn then tag the snp as non-syn
		if (transcripts != null) {
			for (Boolean b:transcripts.get_second()) {
				if (!b) {
					syn = false;
					break;
				}
			}
			trans = transcripts.get_first();
			tags = transcripts.get_second();
		}
		if (overlapGenes != null && overlapGenes.size() > 0) {
			if (overlapExons != null && overlapExons.size() > 0) {
				for (Gene g: overlapGenes) {
					if (!gIds.contains(g.getAccessionID())){
						gIds.add(g.getAccessionID());
					}
				}
				for (Exon e:overlapExons) {
					if (!eIds.contains(e.getAccessionID())){
						eIds.add(e.getAccessionID());
					}
				}
				geneIds.addAll(gIds);
				exonIds.addAll(eIds);
				return new SNPAnnotationRecord(SNPAnnotationRecord.EXON, syn, geneIds, exonIds, trans, tags);
			} else {
				//the snp is in introns
				for (Gene g: overlapGenes) {
					if (!gIds.contains(g.getAccessionID())){
						gIds.add(g.getAccessionID());
					}
				}
				geneIds.addAll(gIds);
				return new SNPAnnotationRecord(SNPAnnotationRecord.INTRON, syn, geneIds, exonIds, trans, tags);
			}
		} else {
			// the snp is in intragenic region.
			return new SNPAnnotationRecord(SNPAnnotationRecord.INTRAGENTIC, syn, geneIds, exonIds, trans, tags);
		}
	}


	/**
	 * returns the dbsnpIds for a given snpId
	 * @param snpId
	 * @return
	 */
	public static ArrayList <String> getDBSNPIdsBySNPId(int snpId){
		if (psGetDBSNPIdBySNPId  == null) {
			createPsGetDBSNPIdBySNPId();
		}
		PSQLutils.ps_set_param(psGetDBSNPIdBySNPId, 1, snpId);
		ResultSet rs = PSQLutils.ps_get_resultset(psGetDBSNPIdBySNPId);
		ArrayList <String> dbsnpIds = new ArrayList <String> ();
		while (PSQLutils.do_next(rs)) {
			String fn = PSQLutils.get_field_String(rs, "field_name");
			if (fn.toLowerCase().contains("dbsnp")) {
				dbsnpIds.add(PSQLutils.get_field_String(rs, "notes"));
			}
		}
		PSQLutils.close_resultset(rs);
		return dbsnpIds;
	}
	
	public static ArrayList<SNPDBRecord> getSNPsDBSNPIds(ArrayList<SNP> snpList) {
		if (psGetDBSNPIdBySNPId  == null) {
			createPsGetDBSNPIdBySNPId();
		}
		
		ArrayList <SNPDBRecord> results = new ArrayList <SNPDBRecord> ();
		for (SNP s: snpList) {
			PSQLutils.ps_set_param(psGetDBSNPIdBySNPId, 1, s.get_id());
			ResultSet rs = PSQLutils.ps_get_resultset(psGetDBSNPIdBySNPId);
			ArrayList <String> dbsnpIds = new ArrayList <String> ();
			while (PSQLutils.do_next(rs)) {
				String fn = PSQLutils.get_field_String(rs, "field_name");
				if (fn.toLowerCase().contains("dbsnp")) {
					dbsnpIds.add(PSQLutils.get_field_String(rs, "notes"));
				}
			}
			PSQLutils.close_resultset(rs);
			if (dbsnpIds.size() == 0) {
				dbsnpIds  = null;
			}
			results.add(new SNPDBRecord (s, dbsnpIds));
		}
		return results;
	}

	
	public static ArrayList<SNPObsDBRecord> setIsInDbsnpTagForSNPObs(ArrayList<SNPObsRecord> snpList) {
		if (psGetDBSNPIdBySNPId  == null) {
			createPsGetDBSNPIdBySNPId();
		}
		
		ArrayList <SNPObsDBRecord> results = new ArrayList <SNPObsDBRecord> ();
		for (SNPObsRecord s: snpList) {
			PSQLutils.ps_set_param(psGetDBSNPIdBySNPId, 1, s.get_id());
			ResultSet rs = PSQLutils.ps_get_resultset(psGetDBSNPIdBySNPId);
			ArrayList <String> dbsnpIds = new ArrayList <String> ();
			boolean isIndbsnp = false;
			while (PSQLutils.do_next(rs)) {
				String fn = PSQLutils.get_field_String(rs, "field_name");
				if (fn.toLowerCase().contains("dbsnp")) {
					isIndbsnp = true;
					break;
				}
			}
			PSQLutils.close_resultset(rs);
			if (isIndbsnp) {
				dbsnpIds.add("in_dbsnp");
			} else {
				dbsnpIds.add("not_in_dbsnp");
			}
			results.add(new SNPObsDBRecord (s, dbsnpIds));
		}
		return results;
	}

	public static ArrayList<SNPDBRecord> setIsInDbsnpTag(ArrayList<SNP> snpList) {
		if (psGetDBSNPIdBySNPId  == null) {
			createPsGetDBSNPIdBySNPId();
		}
		
		ArrayList <SNPDBRecord> results = new ArrayList <SNPDBRecord> ();
		for (SNP s: snpList) {
			PSQLutils.ps_set_param(psGetDBSNPIdBySNPId, 1, s.get_id());
			ResultSet rs = PSQLutils.ps_get_resultset(psGetDBSNPIdBySNPId);
			ArrayList <String> dbsnpIds = new ArrayList <String> ();
			boolean isIndbsnp = false;
			while (PSQLutils.do_next(rs)) {
				String fn = PSQLutils.get_field_String(rs, "field_name");
				if (fn.toLowerCase().contains("dbsnp")) {
					isIndbsnp = true;
					break;
				}
			}
			PSQLutils.close_resultset(rs);
			if (isIndbsnp) {
				dbsnpIds.add("in_dbsnp");
			} else {
				dbsnpIds.add("not_in_dbsnp");
			}
			results.add(new SNPDBRecord (s, dbsnpIds));
		}
		return results;
	}

	private static void createPsGetDBSNPIdBySNPId() {
		String ps = "select a.notes, b.field_name from annotation as a, annotation_XLAT as b " +
		"where a.snp_id= ? and a.xlat_id = b.xlat_id" ;
		psGetDBSNPIdBySNPId = psqlu.ps_create(ps);
	}

	private static HashMap<Integer, String> getAllLibIdName (boolean cancer) {
		String q = "select name, library_id from library where cancer = " + cancer;

		HashMap<Integer, String> res = new HashMap<Integer, String> (); 
		ResultSet rs = psqlu.select_statement(q);
		while(PSQLutils.do_next(rs)){
			res.put(PSQLutils.get_field_Integer(rs, "library_id"),	PSQLutils.get_field_String(rs, "name"));
		}
		return res;
	}

	
	public static void storeAllExclusiveSNPs(int maxLibs, String outPath, boolean cancer) {

		//get things that are found in cancers
		HashMap<Integer, String> libraries = getAllLibIdName(cancer);
		String q = null;
		String name = "";
		if (cancer) {
			name = "tumor";
		} else {
			name = "control";
		}

		FileOut fo = new FileOut(LB, outPath+"/" + name + ".snps.txt", false);

		if (libraries == null || libraries.size() == 0) {
			LB.error(name + " library list is empty");
			LB.die();
			return;
		} else {
			//writing library names
			FileOut f = new FileOut(LB, outPath + "/" + name + ".libraries.txt", false);
			boolean first = true;
			for (Integer i : libraries.keySet()) {
				if (first){
					f.write(libraries.get(i));
					first = false;
				} else {
					f.write("\t"+libraries.get(i));
				}
			}
			f.writeln("");
			f.close();
			first = true;
			StringBuffer tQ = new StringBuffer();
			tQ.append("select c.snp_id as snp_id, c.chromosome as chromosome, c.position as position, " +
					  "c.canonical as canonical, c.observed as observed, " +
					  "a.cancer as cancer, a.normal as normal, b.canonical_obs as canonical_obs, " +
					  "b.variation_obs as variation_obs, b.library_id as library_id" +
					  " from snp as c, snpcancernormalcount as a, observations as b" +
					  " where a.snp_id = c.snp_id");
			if (maxLibs >= 0) {
				if (cancer) {
					tQ.append(" and a.normal <= " + maxLibs);
				} else {
					tQ.append(" and a.cancer <= " + maxLibs);
				}
			}
			tQ.append(" and b.snp_id = a.snp_id and b.library_id in (");

			for (Integer i : libraries.keySet()) {
				if (!first) {
					tQ.append(", ");
				} else {
					first = false;
				}
				tQ.append(i);
			}
			tQ.append(")");
			//tQ.append(" limit 100");

			q = tQ.toString();
		}
		
		LB.debug("Get list of SNPs");
		ResultSet rs = psqlu.select_statement_large_query(q);
		LB.debug("Storing list of SNPs");
		int c=0;
		while (PSQLutils.do_next(rs)) {
			// ESCA-JAVA0285:
			String libName  = libraries.get(PSQLutils.get_field_Integer(rs, "library_id"));
			if(++c % 1000 == 0) { 
				LB.debug("wrote " + c + " somatic snps");
				fo.flush();
			}
			/**
			 * SNPObsRecord (String chr, int pos, char alt, char cannon, int variationObs,
			 *  int canonicalObs, int cancerObs, int normalObs, String libName, int id) {
			 */
			SNPObsRecord so = new SNPObsRecord( PSQLutils.get_field_String(rs, "chromosome"),
												PSQLutils.get_field_Integer(rs, "position"),
												PSQLutils.get_field_String(rs, "observed").charAt(0),
												PSQLutils.get_field_String(rs, "canonical").charAt(0),
												PSQLutils.get_field_Integer(rs, "variation_obs"),
												PSQLutils.get_field_Integer(rs, "canonical_obs"),
												PSQLutils.get_field_Integer(rs, "cancer"),
												PSQLutils.get_field_Integer(rs, "normal"),
												libName,
												PSQLutils.get_field_Integer(rs, "snp_id")
												);
			fo.writeln(so.toString());
		}		
		fo.close();
	}


	/**
	 * returns the transcripts including the snp and whether the snp is synonomous for the transcript or not
	 * @param LB
	 * @param snp
	 * @param map
	 * @return
	 */
	@SuppressWarnings("unchecked")
	public static SNP_TYPE getSNPType(Log_Buffer LB, SNP snp, EnsemblMaps map) {
		//ArrayList<Transcript> transcripts = map.get_transcripts(snp.get_chromosome(), snp.get_position());
		String chr = snp.get_chromosome();
		if (chr.toLowerCase().contentEquals("m")){
			chr = "MT";
		}
		
		if (!Ensembl.isValidChromosome(chr)){
			return SNP_TYPE.UNKNOWN;
		}
		
		ArrayList<Exon> overlapExons = map.get_exons(chr, snp.get_position());
		ArrayList<Transcript> transcripts = new ArrayList<Transcript>();
		for (Exon ee: overlapExons) {
			transcripts.addAll(ee.getTranscripts());
		}
		
		if (transcripts.size() == 0) {
			return SNP_TYPE.NON_CODING;
		}

		final int TEN = 10;
		int position = snp.get_position();
		char alt = snp.get_new_base();
		char canonical = snp.get_snp_cannonical();
		boolean SynFlag = true;
		for (Transcript t : transcripts ) {
			if (!SynFlag) {
				//if there is a trasncript in which snp is non-syn then we call the snp non-syn
				break;
			}
			String Accession = t.getAccessionID();			
			StringBuffer NewTranscript = new StringBuffer();
			// ESCA-JAVA0269: This variable is actually used, it just isn't recognized by the Enerjy interface.
			StringBuffer OldTranscript = new StringBuffer();
			StringBuffer Mod_Exon = new StringBuffer();
			Translation t_translation = t.getTranslation();
			// ESCA-JAVA0049:
			List<Exon> exons_in_transc = t.getExons(); // get Exons for transcript
			for (Exon e : exons_in_transc) {
				Sequence exon_seq = e.getSequence();
				if (exon_seq.getString().length() > 10000){
					continue;
				}
				Location el = e.getLocation(); // get start and end of exon
				int strand = el.getStrand();
				String exon_baseSeq = exon_seq.getString();
				OldTranscript.append(exon_baseSeq);
				Mod_Exon = new StringBuffer(exon_baseSeq);
				int exon_start = el.getStart();
				int exon_end = el.getEnd();
				if (position >= exon_start && position <= exon_end) {
					int pos_in_exon = 0;
					if (strand == -1) { // get relative position
						pos_in_exon = (exon_end - position);
						Mod_Exon.setCharAt(pos_in_exon, Utilities.Flip_Base(alt));
					} else {
						pos_in_exon = (position - exon_start);
						Mod_Exon.setCharAt(pos_in_exon, alt);
					}
					if (strand == 1 && canonical != exon_baseSeq.charAt(pos_in_exon)) {
						LB.warning("canonical not matching: can:" + canonical
								+ " mod_exon " + exon_baseSeq.charAt(pos_in_exon) + " strand: " + strand);
						LB.warning("Mod_Exon: " + exon_baseSeq.substring(
								 (pos_in_exon - TEN < 0) ? 0 : pos_in_exon-TEN,
								 (pos_in_exon + TEN >= exon_baseSeq.length()) ? exon_baseSeq.length() : pos_in_exon + TEN ));
					} else if (strand == -1 && canonical != Utilities.Flip_Base(exon_baseSeq.charAt(pos_in_exon))) {
						LB.warning("canonical not matching: can:" + canonical
								+ " mod_exon " + Utilities.Flip_Base(exon_baseSeq.charAt(pos_in_exon)) + " strand: " + strand);
						LB.warning("Mod_Exon: " + exon_baseSeq.substring(
								 (pos_in_exon - TEN < 0) ? 0 : pos_in_exon-TEN,
								 (pos_in_exon + TEN >= exon_baseSeq.length()) ? exon_baseSeq.length() : pos_in_exon + TEN ));
					}
				}
				NewTranscript.append(Mod_Exon);
			}
			if (t_translation != null) { // so long as this is actually a
											// coding exon, we'll process it
				String codingDNA = t_translation.getSequence().getString();
				// codingDNA is the coding part of the transcript
				codingDNA = Utilities.remove_spurious_Ns(codingDNA, "human");
				codingDNA = Utilities.remove_all_Xs(codingDNA);
				String peptide = t_translation.getPeptide();
				int index_start = OldTranscript.indexOf(codingDNA);
				int index_end = index_start + (codingDNA.length() - 1);
				if (index_start  < 0 || index_end < 0) {
					LB.error("Skipping transcript with index < 0");
					LB.error("index_start: " + index_start + "\tindex_end: "
							+ index_end + "\tMod_exon length: "
							+ Mod_Exon.length());
					continue;
				}
				String Mod_peptide = SequenceUtil.dna2protein(NewTranscript
						.substring(index_start, index_end - 1), true);
				peptide = Utilities.remove_all_Xs(peptide);
				Mod_peptide = Utilities.remove_all_Xs(Mod_peptide);
				if (index_start == -1) {
					LB.warning("Can't find sequence in transcript: "
							+ Accession + " Error!");
					LB.warning("NewTranscript: " + NewTranscript);
					LB.warning("OldTranscript: " + OldTranscript);
					LB.warning("codingDNA:     " + codingDNA);
				} else {
					if (!isSynonomousTranscripts(LB, Mod_peptide, peptide, NewTranscript.toString(), 
							index_start, index_end)){					
						SynFlag = false;
						break;
					}
				}
			}
		}
		if (SynFlag) {
			return SNP_TYPE.SYNOUNYMOUS;
		} else {
			return SNP_TYPE.NON_SYNOUNYMOUS;
		}
	}

	/**
	 * for each snp returns the number of libraries in the library list that it occurs in.
	 * @param snps
	 * @param libraries
	 * @return
	 */

	public static ArrayList <Integer> getSNPcountInLibraryList(ArrayList <SNP> snps,
			ArrayList<String> libraries) {
		
		ArrayList <Integer> results = new ArrayList <Integer>();
		if (libraries.size() == 0){
			for (int i= 0; i<snps.size(); i++){
				results.add(0);
			}
			return results;
		}
		String libs = "";
		for (String l:libraries){
			if (libs.length() == 0){
				libs = "'" + l + "'";
			} else {
				libs += ",'" + l + "'";
			}
		}	

		String q = "SELECT count(s.snp_id) from observations as o, snp as s, library as l WHERE " +
					"s.snp_id = o.snp_id AND l.library_id = o.library_id AND " +
					"s.snp_id = ? AND l.name in (" + libs + ")";
		PreparedStatement ps = psqlu.ps_create(q);
		
		for (SNP s:snps){
			PSQLutils.ps_set_param(ps, 1, s.get_id());
			ResultSet rs = PSQLutils.ps_get_resultset(ps);
			PSQLutils.do_next(rs);
			results.add(PSQLutils.get_field_Integer(rs, 1));
		}
		return results;
	}
	
	/**
	 * Stores the id's of the snps that exists in the set of input libraries.
	 * @param libraries
	 * @param outPath
	 * @param minSnpObs
	 * @param minSnpPercentage
	 */
	public static void storeSNP_IdsInLibraySet(ArrayList <String> libraries, String outPath, int minSnpObs, float minSnpPercentage){

		if (libraries == null || libraries.size() == 0) {
			LB.error("library list is empty");
			LB.die();
			return;
		}
		String libNames = "'" + libraries.get(0) + "'" ;
		for (int i=1; i<libraries.size(); i++){
			libNames += ",'" + libraries.get(i) + "'" ;
		}
		String q = "SELECT name, library_id FROM library where name in (" + libNames + ")";
		ResultSet rs = psqlu.select_statement(q);

		String libraryIds = "";
		HashMap<Integer, String> idNameMap = new HashMap<Integer, String> ();
		while(PSQLutils.do_next(rs)){
			int id = PSQLutils.get_field_Integer(rs, "library_id");
			String name = PSQLutils.get_field_String(rs, "name");
			if (libraryIds .length() ==0 ){
				libraryIds  = ""+id;
			} else {
				libraryIds  += "," + id;
			}
			idNameMap.put(id, name);
		}

		PSQLutils.close_resultset(rs);
		FileOut fo = new FileOut(LB, outPath, false);

		q = "select snp_id, library_id, variation_obs, canonical_obs, coverage from observations where " +
		"library_id in (" + libraryIds + ")";

		if (minSnpObs > 0 ){
			q += " and variation_obs >= " + minSnpObs; 
		}		
		if (minSnpPercentage > 0 ){
			q += " and (float)(variation_obs)/coverage >= " + minSnpPercentage;
		}
		
		//q += " limit 1000";
		LB.debug("Get list of SNPs");
		rs = psqlu.select_statement_large_query(q);
		LB.debug("Storing list of SNPs");
		int c=0;
		while (PSQLutils.do_next(rs)) {
			// ESCA-JAVA0285:
			String libName  = idNameMap.get(PSQLutils.get_field_Integer(rs, "library_id"));
			int snpId = PSQLutils.get_field_Integer(rs, "snp_id");
			if(++c % 1000 == 0) { 
				LB.debug("wrote " + c + " snps");
				fo.flush();
			}
			int varObs = PSQLutils.get_field_Integer(rs, "variation_obs");
			int canonicalObs = PSQLutils.get_field_Integer(rs, "canonical_obs");
			int coverage = PSQLutils.get_field_Integer(rs, "coverage");
			fo.writeln(snpId + "\t" + libName + "\t" + varObs + "\t" + canonicalObs + "\t" + coverage);
		}		
		LB.debug("wrote " + c + " snps");
		fo.close();
	}


	
	/**
	 * Stores the id's of the snps that exists in the set of input libraries.
	 * @param library
	 * @param outPath
	 * @param minSnpObs
	 * @param minSnpPercentage
	 */
	public static void storeSNP_IdsInLibray(String library, String outPath, int minSnpObs, float minSnpPercentage){

		if (library == null || library.length() == 0) {
			LB.error("library name is empty");
			LB.die();
			return;
		}
		String q = "SELECT library_id FROM library where name = '" + library+ "'";
		ResultSet rs = psqlu.select_statement(q);
		int libraryId = -1;
		if (PSQLutils.do_next(rs)){
			libraryId = PSQLutils.get_field_Integer(rs, "library_id");
		} else {
			LB.error("library " + library + " does not exist in the database");
			return;
		}

		PSQLutils.close_resultset(rs);
		q = "select snp_id, library_id, variation_obs, canonical_obs, coverage from observations where " +
			"library_id = " + libraryId;

		if (minSnpObs > 0 ){
			q += " and variation_obs >= " + minSnpObs; 
		}		
		if (minSnpPercentage > 0 ){
			q += " and (float)(variation_obs)/coverage >= " + minSnpPercentage;
		}
		
		//q += " limit 1000";
		LB.debug("Get list of SNPs");
		rs = psqlu.select_statement_large_query(q);
		LB.debug("Storing list of SNPs");
		int c=0;
		FileOut fo = new FileOut(LB, outPath, false);
		fo.writeln("#snpId\tvarObs\tcanonicalObs\tcoverage");
		
		while (PSQLutils.do_next(rs)) {
			// ESCA-JAVA0285:
			int snpId = PSQLutils.get_field_Integer(rs, "snp_id");
			if(++c % 1000000 == 0) { 
				LB.debug("wrote " + c + " snps");
				fo.flush();
			}
			int varObs = PSQLutils.get_field_Integer(rs, "variation_obs");
			int canonicalObs = PSQLutils.get_field_Integer(rs, "canonical_obs");
			int coverage = PSQLutils.get_field_Integer(rs, "coverage");
			fo.writeln(snpId + "\t" + varObs + "\t" + canonicalObs + "\t" + coverage);
		}		
		LB.debug("wrote " + c + " snps");
		fo.close();
	}

	/**
	 * returns snp information by snp id
	 * @param snpId
	 * @return
	 */
	public static SNP getSNPInfoById(int snpId) {
		if (get_snps_ps_byID == null){
			create_get_snps_by_id();
		}
		/*
		if (getCancerNormalCount == null){
			createGetCancerNormalCount();
		}
		*/
		PSQLutils.ps_set_param(get_snps_ps_byID, 1, snpId);
		ResultSet rs = PSQLutils.ps_get_resultset(get_snps_ps_byID);
		if (!PSQLutils.do_next(rs)){
			return null;
		}
		//chromosome | position | canonical | observed
		int n = -1, c = -1;
		/*
		PSQLutils.ps_set_param(getCancerNormalCount, 1, snpId);
		ResultSet cnc = PSQLutils.ps_get_resultset(getCancerNormalCount);
		if (getCancerNormalCount == null) {
			createGetCancerNormalCount();
		}
		int n = 0, c = 0;
		if (PSQLutils.do_next(cnc)){
			c = PSQLutils.get_field_Integer(cnc, "cancer");
			n = PSQLutils.get_field_Integer(cnc, "normal");			
		}
		 */
		SNP s = new SNP(
				PSQLutils.get_field_String(rs, "chromosome"),
				PSQLutils.get_field_Integer(rs, "position"),
				PSQLutils.get_field_String(rs, "observed").charAt(0),
				PSQLutils.get_field_String(rs, "canonical").charAt(0),
				0,
				0,
				0,0,0,0,snpId,c,n,0);
		//PSQLutils.close_resultset(cnc);
		PSQLutils.close_resultset(rs);
		return s;
	}

	/**
	 * Stores the id's of the snps that exists in the cancer/control libraries.
	 * @param outPath
	 * @param minSnpObs
	 * @param minSnpPercentage
	 * @param cancer
	 */
	public static void storeCancerControlSNP_Ids(String outPath, int minSnpObs, float minSnpPercentage, boolean cancer){

		String q = "SELECT name, library_id FROM library where cancer = " + cancer;
		ResultSet rs = psqlu.select_statement(q);
		String libraryIds = "";
		HashMap<Integer, String> idNameMap = new HashMap<Integer, String> ();
		while(PSQLutils.do_next(rs)){
			int id = PSQLutils.get_field_Integer(rs, "library_id");
			String name = PSQLutils.get_field_String(rs, "name");
			if (libraryIds .length() ==0 ){
				libraryIds  = ""+id;
			} else {
				libraryIds += "," + id;
			}
			idNameMap.put(id, name);
		}

		PSQLutils.close_resultset(rs);
		FileOut fo = new FileOut(LB, outPath, false);

		q = "select snp_id, o.library_id, variation_obs, canonical_obs, coverage from observations as o, library as l where " +
			"o.library_id = l.library_id and l.cancer = " + cancer;

		if (minSnpObs > 0 ){
			q += " and variation_obs >= " + minSnpObs; 
		}		
		if (minSnpPercentage > 0 ){
			q += " and (float)(variation_obs)/coverage >= " + minSnpPercentage;
		}
		
		//q += " limit 1000";
		LB.debug("Get list of SNPs");
		rs = psqlu.select_statement_large_query(q);
		LB.debug("Storing list of SNPs");
		int c=0;
		while (PSQLutils.do_next(rs)) {
			// ESCA-JAVA0285:
			String libName  = idNameMap.get(PSQLutils.get_field_Integer(rs, "library_id"));
			int snpId = PSQLutils.get_field_Integer(rs, "snp_id");
			if(++c % 100000 == 0) { 
				LB.debug("wrote " + c + " snps");
				fo.flush();
			}
			int varObs = PSQLutils.get_field_Integer(rs, "variation_obs");
			int canonicalObs = PSQLutils.get_field_Integer(rs, "canonical_obs");
			int coverage = PSQLutils.get_field_Integer(rs, "coverage");
			fo.writeln(snpId + "\t" + libName + "\t" + varObs + "\t" + canonicalObs + "\t" + coverage);
		}		
		LB.debug("wrote " + c + " snps");
		fo.close();
	}

	
	/**
	 * Stores the id's of the snps that exists in the cancer/control libraries.
	 * @param outPath
	 * @param minSnpObs
	 * @param minSnpPercentage
	 * @param cancer
	 */
	public static void storeCancerControlSNP_IdsByLibrary(String outPath, HashSet <String> libraries, int minSnpObs, float minSnpPercentage, boolean cancer){

		String q = "SELECT name, library_id FROM library where cancer = " + cancer;
		ResultSet rs = psqlu.select_statement(q);

		HashMap<Integer, String> idNameMap = new HashMap<Integer, String> ();
		HashMap<String, Integer> NameIDMap = new HashMap<String, Integer> ();
		HashMap <String, FileOut> fileMap = new HashMap <String, FileOut> ();
		while(PSQLutils.do_next(rs)){
			int id = PSQLutils.get_field_Integer(rs, "library_id");
			String name = PSQLutils.get_field_String(rs, "name");
			idNameMap.put(id, name);
			NameIDMap.put(name, id);
		}

		PSQLutils.close_resultset(rs);

		q = "select snp_id, o.library_id, variation_obs, canonical_obs, coverage from observations as o, library as l where " +
			"o.library_id = l.library_id and l.cancer = " + cancer;
		
		if (minSnpObs > 0 ){
			q += " and variation_obs >= " + minSnpObs; 
		}		
		if (minSnpPercentage > 0 ){
			q += " and cast(variation_obs as float)/coverage >= " + minSnpPercentage;
		}
		
		if (libraries != null && libraries.size() != 0 && libraries.size() < MIN_LIBS_TO_USE_IN_OPT){
			String libStr = "";
			for (String l:libraries){
				if (libStr.length() == 0){
					if (NameIDMap.get(l) != null){
						libStr = "" + NameIDMap.get(l);
					}
				} else {
					if (NameIDMap.get(l) != null){
						libStr += "," + NameIDMap.get(l);
					}
				}
			}
			q += " and o.library_id in (" + libStr + ")";
		}
		//q += " limit 10000";
		LB.debug("Get list of SNPs");
		rs = psqlu.select_statement_large_query(q);
		LB.debug("Storing list of SNPs");
		int c = 0;
		while (PSQLutils.do_next(rs)) {
			// ESCA-JAVA0285:
			String libName  = idNameMap.get(PSQLutils.get_field_Integer(rs, "library_id"));
			if (libraries != null && libraries.size() != 0 && !libraries.contains(libName)){
				continue;
			}
			int snpId = PSQLutils.get_field_Integer(rs, "snp_id");
			if(++c % 1000000 == 0) { 
				LB.debug("wrote " + c + " snps");
				for (String lib:fileMap.keySet()){
					fileMap.get(lib).flush();
				}
			}
			int varObs = PSQLutils.get_field_Integer(rs, "variation_obs");
			int canonicalObs = PSQLutils.get_field_Integer(rs, "canonical_obs");
			int coverage = PSQLutils.get_field_Integer(rs, "coverage");
			if (!fileMap.containsKey(libName)) {
				fileMap.put(libName, new FileOut(LB, outPath+"/"+libName, false));
				fileMap.get(libName).writeln("#snpId\tvarObs\tcanonicalObs\tcoverage");
			}
			fileMap.get(libName).writeln(snpId + "\t" + varObs + "\t" + canonicalObs + "\t" + coverage);
		}		
		for (String lib:fileMap.keySet()){
			fileMap.get(lib).close();
		}
		LB.debug("wrote " + c + " snps");
		/*
		LB.debug("removing redundant ids");
		for (String lib:fileMap.keySet()){
			FileIn in = new FileIn(LB, outPath+"/"+lib, "\t", true);
			String [] line = null;
			HashMap <Integer, String> uniqueId = new HashMap <Integer, String> ();
			while ((line = in.get_next()) != null) {
				if (line[0].startsWith("#")){
					continue;
				}
				if (!uniqueId.containsKey(Integer.valueOf(line[0]))){
					uniqueId.put(Integer.valueOf(line[0]), line[1] + "\t" + line[2] + "\t" + line[3]);
				}
			}
			in.close();
			FileOut out = new FileOut(LB, outPath+"/"+lib, false);
			out.writeln("#\tsnpId\tvarAlleleCount\tcanonicalAlleleCount\tcoverage");
			for (int snpId:uniqueId.keySet()){
				out.writeln(snpId + "\t" + uniqueId.get(snpId));
			}
			out.close();
		}
		LB.debug("removing redundant ids done");
		*/
	}

	/**
	 * Stores the snp_id, variation_obs, canonical_obs, and coverage for each library in the database in a separate file.
	 * 
	 * @param outPath
	 */
	public static void storeAllSNP_IdsByLibrary(String outPath){

		String q = "SELECT name, library_id FROM library";
		ResultSet rs = psqlu.select_statement(q);

		HashMap<Integer, String> idNameMap = new HashMap<Integer, String> ();
		HashMap <String, FileOut> fileMap = new HashMap <String, FileOut> ();
		while(PSQLutils.do_next(rs)){
			int id = PSQLutils.get_field_Integer(rs, "library_id");
			String name = PSQLutils.get_field_String(rs, "name");
			idNameMap.put(id, name);
		}

		PSQLutils.close_resultset(rs);

		q = "select snp_id, o.library_id, variation_obs, canonical_obs, coverage from observations as o, library as l where " +
			"o.library_id = l.library_id";
			
		//q += " limit 10000";
		LB.debug("Get list of SNPs");
		rs = psqlu.select_statement_large_query(q);
		LB.debug("Storing list of SNPs");
		int c = 0;
		while (PSQLutils.do_next(rs)) {
			// ESCA-JAVA0285:
			String libName  = idNameMap.get(PSQLutils.get_field_Integer(rs, "library_id"));
			int snpId = PSQLutils.get_field_Integer(rs, "snp_id");
			if(++c % 1000000 == 0) { 
				LB.debug("wrote " + c + " snps");
				for (String lib:fileMap.keySet()){
					fileMap.get(lib).flush();
				}
			}
			int varObs = PSQLutils.get_field_Integer(rs, "variation_obs");
			int canonicalObs = PSQLutils.get_field_Integer(rs, "canonical_obs");
			int coverage = PSQLutils.get_field_Integer(rs, "coverage");
			if (!fileMap.containsKey(libName)) {
				fileMap.put(libName, new FileOut(LB, outPath+"/"+libName, false));
				//fileMap.get(libName).writeln("#\tsnpId\tvarObs\tcanonicalObs\tcoverage");
			}
			fileMap.get(libName).writeln(snpId + "\t" + varObs + "\t" + canonicalObs + "\t" + coverage);
		}		
		for (String lib:fileMap.keySet()){
			fileMap.get(lib).close();
		}
		LB.debug("wrote " + c + " snps");
		LB.debug("removing redundant ids");
		int i = 1;
		for (String lib:fileMap.keySet()){
			FileIn in = new FileIn(LB, outPath+"/"+lib, "\t", true);
			String [] line = null;
			HashMap <Integer, String> uniqueId = new HashMap <Integer, String> ();
			while ((line = in.get_next()) != null) {
				if (!uniqueId.containsKey(Integer.valueOf(line[0]))){
					uniqueId.put(Integer.valueOf(line[0]), line[1] + "\t" + line[2] + "\t" + line[3]);
				}
			}
			in.close();
			FileOut out = new FileOut(LB, outPath+"/"+lib, false);
			out.writeln("#\tsnpId\tvarObs\tcanonicalObs\tcoverage");
			for (int snpId:uniqueId.keySet()){
				out.writeln(snpId + "\t" + uniqueId.get(snpId));
			}
			out.close();
			LB.debug("processed " + lib + " (" + i++ + "/" + fileMap.keySet().size() + ")");
		}
		LB.debug("removing redundant ids done");

	}

	public static void storeSNP_IdsCompleteSet(String outPath) {
		String q = "SELECT name, library_id FROM library ";
		ResultSet rs = psqlu.select_statement(q);
		HashMap<Integer, String> idNameMap = new HashMap<Integer, String> ();
		while(PSQLutils.do_next(rs)){
			int id = PSQLutils.get_field_Integer(rs, "library_id");
			String name = PSQLutils.get_field_String(rs, "name");
			idNameMap.put(id, name);
		}

		PSQLutils.close_resultset(rs);
		FileOut fo = new FileOut(LB, outPath, false);
		fo.writeln("# snp_id\tlib_id\tsnp_obs\tcanonical_obs\tcoverage");
		q = "select snp_id, o.library_id, variation_obs, canonical_obs, coverage from observations as o, library as l where " +
			"o.library_id = l.library_id ";
		
		//q += " limit 1000";
		LB.debug("Get list of SNPs");
		rs = psqlu.select_statement_large_query(q);
		LB.debug("Storing list of SNPs");
		int c=0;
		while (PSQLutils.do_next(rs)) {
			// ESCA-JAVA0285:
			String libName  = idNameMap.get(PSQLutils.get_field_Integer(rs, "library_id"));
			int snpId = PSQLutils.get_field_Integer(rs, "snp_id");
			if(++c % 1000000 == 0) { 
				LB.debug("wrote " + c + " snps");
				fo.flush();
			}
			int varObs = PSQLutils.get_field_Integer(rs, "variation_obs");
			int canonicalObs = PSQLutils.get_field_Integer(rs, "canonical_obs");
			int coverage = PSQLutils.get_field_Integer(rs, "coverage");
			fo.writeln(snpId + "\t" + libName + "\t" + varObs + "\t" + canonicalObs + "\t" + coverage);
		}		
		LB.debug("wrote " + c + " snps");
		fo.close();
		
	}


	public static boolean isInDBSNPbySNPid(int snpId, String dbsnpVer) {
		if (PSinDBSNPbySNPid == null || !curDBSNPver.contentEquals(dbsnpVer)){
			createPSinDBSNPbySNPid (dbsnpVer);
		}
		PSQLutils.ps_set_param(PSinDBSNPbySNPid, 1, snpId);
		ResultSet rs = PSQLutils.ps_get_resultset(PSinDBSNPbySNPid);
		if (PSQLutils.do_next(rs)){
			PSQLutils.close_resultset(rs);
			return true;
		}
		PSQLutils.close_resultset(rs);
		return false;
	}

	private static void createPSinDBSNPbySNPid(String dbsnpVer) {
		curDBSNPver = dbsnpVer;
		String q = "select xlat_id from annotation_xlat where field_name = 'dbsnp"+dbsnpVer+"'";

		ResultSet rs = psqlu.select_statement(q);
		int xlatId = 0;
		if (PSQLutils.do_next(rs)){
			xlatId = PSQLutils.get_field_Integer(rs, "xlat_id");
		} else {
			LB.error("dbsnp" + dbsnpVer + " does not exists in the database");
			LB.die();
		}
		PSQLutils.close_resultset(rs);
		q = "select snp_id from annotation where xlat_id = " + xlatId + " and snp_id = ? limit 1";
		PSinDBSNPbySNPid = psqlu.ps_create(q);
	}

	public static boolean isRNAeditBySNPid(int snpId) {
		if (PSisRNAeditBySNPid == null ){
			createPSisRNAeditBySNPid ();
		}
		PSQLutils.ps_set_param(PSisRNAeditBySNPid, 1, snpId);
		ResultSet rs = PSQLutils.ps_get_resultset(PSisRNAeditBySNPid);
		if (PSQLutils.do_next(rs)){
			PSQLutils.close_resultset(rs);
			return true;
		}
		PSQLutils.close_resultset(rs);
		return false;
	}

	private static void createPSisRNAeditBySNPid() {

		String q = "select snp_id from annotation where xlat_id in (6,7,8) and snp_id = ? limit 1";
		PSisRNAeditBySNPid  = psqlu.ps_create(q);
	}


	/**
	 * returns the annotation records for an snp in the database.
	 * @param snpId
	 * @return
	 */
	public static HashSet <String> getAnnotationsInDB(int snpId) {
		HashSet <String> res = new HashSet <String> ();
		String q = "select x.* from annotation as a, annotation_xlat as x " +
					"where a.xlat_id = x.xlat_id and a.snp_id = " + snpId;
		
		ResultSet rs = psqlu.select_statement(q);
		while (PSQLutils.do_next(rs)){
			String fieldName = PSQLutils.get_field_String(rs, "field_name");
			String desc = PSQLutils.get_field_String(rs, "description");
			
			if (desc != null && desc.toLowerCase().contains("rna edit")){
				res.add("rna_edit");
			} else {
				res.add(fieldName);
			}
				
		}
		return res;
	}
	
	public static String findMatchedNormal(String lib, String libraryTable) {
		String q = "select l2.name from matched_normals as m, " + libraryTable + " as l1" +
				", " +  libraryTable + " as l2 where l1.library_id = m.library_id_cancer and " +
				" m.library_id_normal = l2.library_id and l1.name = '" + lib + "'";
		
		ResultSet rs = psqlu.select_statement(q);
		if (PSQLutils.do_next(rs)){
			return PSQLutils.get_field_String(rs, 1);
		}
		return null;
	}

	
	/**
	 * returns the cancer normal count for a set of snps from the coordinates of the snps
	 * @param s
	 * @return
	 */
	public static ArrayList <Tuple<ArrayList<String>, ArrayList<String>>> getCancerNormalLibsByObs(ArrayList <SNP> snps){

		ArrayList <Integer> snpIds = new ArrayList <Integer> ();
		for (SNP s:snps){
			if (s.get_id() < 0){
				s.set_id(getSNPIdByPos(s));
			}
			snpIds.add(s.get_id());
		}
		ArrayList <Tuple<ArrayList<String>, ArrayList<String>>> res = getCancerNormalLibs(snpIds);
		int i = 0;
		for (SNP s:snps){
			if (res.get(i) != null){
				s.set_cancer_count(res.get(i).get_first().size());
				s.set_normal_count(res.get(i).get_second().size());
			}
			i++;
		}
		return res;
	}

	/**
	 * returns the cancer normal count from the coordinates of the snp
	 * @param s
	 * @return
	 */
	public static Tuple<ArrayList<String>, ArrayList<String>> getCancerNormalLibsByObs(SNP s){
		if (s.get_id() < 0){
			s.set_id(getSNPIdByPos(s));
			if (s.get_id() < 0){
				return null;
			}
		}
		Tuple<ArrayList<String>, ArrayList<String>> res = getCancerNormalLibs(s.get_id());
		s.set_cancer_count(res.get_first().size());
		s.set_normal_count(res.get_second().size());
		return res;
	}


	/**
	 * returns the list of cancer and normal librarys for each of the the snpIds.
	 * @param snpIds
	 * @return
	 */
	public static ArrayList <Tuple<ArrayList<String>, ArrayList<String>>> getCancerNormalLibs(ArrayList <Integer> snpIds) {
		

		HashMap <Integer, Tuple<ArrayList<String>, ArrayList<String>>> snpIdHash = new HashMap <Integer, Tuple<ArrayList<String>, ArrayList<String>>> ();
		
		for (int id:snpIds){
			snpIdHash.put(id, null);
		}
		
		if (libraryInfo == null){
			createLibraryInfo();	
		}
		
		String q = "select library_id, snp_id from observations";
		ResultSet rs = psqlu.select_statement_large_query(q);
		long c = 0;
		while (PSQLutils.do_next(rs)){
			if (++c % 1000000 == 0){
				LB.debug("processed " + c); 
				//break;
			}
			int snpId = PSQLutils.get_field_Integer(rs, "snp_id");
			if (snpIdHash.containsKey(snpId)){
				int libId = PSQLutils.get_field_Integer(rs, "library_id");
				String lib = libraryInfo.get(libId);
				if (lib != null){
					if (snpIdHash.get(snpId) == null){
						snpIdHash.put(snpId, new Tuple<ArrayList<String>, ArrayList<String>> ( new ArrayList<String>(), new ArrayList<String>()));
					}

					if (libraryCancerInfo.get(libId)){
						snpIdHash.get(snpId).get_first().add(lib.split("\t")[0]);
					} else {
						snpIdHash.get(snpId).get_second().add(lib.split("\t")[0]);;
					}
				}
			}
		}
		
		PSQLutils.close_resultset(rs);
		ArrayList <Tuple<ArrayList<String>, ArrayList<String>>> res = new ArrayList <Tuple<ArrayList<String>, ArrayList<String>>> ();
		
		for (int id:snpIds){
			res.add(snpIdHash.get(id));
		}
		return res;
	}

	/**
	 * returns the list of cancer and normal librarys that the snpId exist in.
	 * @param snpId
	 * @return
	 */
	public static Tuple<ArrayList<String>, ArrayList<String>> getCancerNormalLibs(
			int snpId) {
		if (libraryInfo == null){
			createLibraryInfo();	
		}
		if (PSgetLibraryIdBySNPid == null){
			String q = "select library_id from observations where snp_id = ?";
			PSgetLibraryIdBySNPid  = psqlu.ps_create(q);
		}
		PSQLutils.ps_set_param(PSgetLibraryIdBySNPid, 1, snpId);
		ResultSet rs = PSQLutils.ps_get_resultset(PSgetLibraryIdBySNPid);
		ArrayList <String> cancerLibs = new ArrayList <String> ();
		ArrayList <String> controlLibs = new ArrayList <String> ();
		
		while (PSQLutils.do_next(rs)){
			// ESCA-JAVA0064:
			int libId = PSQLutils.get_field_Integer(rs, "library_id");
			String lib = libraryInfo.get(libId);
			if (lib != null){
				if (libraryCancerInfo.get(libId)){
					cancerLibs.add(lib.split("\t")[0]);
				} else {
					controlLibs.add(lib.split("\t")[0]);
				}
			}
		}
		PSQLutils.close_resultset(rs);

		return new Tuple <ArrayList <String>, ArrayList <String>> (cancerLibs, controlLibs);
	}

	public static HashSet <String> getLibsContainingSNP(int snpId) {
		if (libraryInfo == null){
			createLibraryInfo();	
		}
		if (PSgetLibraryIdBySNPid == null){
			String q = "select library_id from observations where snp_id = ?";
			PSgetLibraryIdBySNPid  = psqlu.ps_create(q);
		}
		PSQLutils.ps_set_param(PSgetLibraryIdBySNPid, 1, snpId);
		ResultSet rs = PSQLutils.ps_get_resultset(PSgetLibraryIdBySNPid);
		HashSet <String> libs = new HashSet <String> ();
		
		while (PSQLutils.do_next(rs)){
			// ESCA-JAVA0064:
			int libId = PSQLutils.get_field_Integer(rs, "library_id");
			String lib = libraryInfo.get(libId);
			if (lib != null){
				libs.add(lib.split("\t")[0]);
			}
		}
		PSQLutils.close_resultset(rs);

		return libs;
	}

	/**
	 * returns the number of libraries by protocol (transcriptome, exon, etc) that contains the snpId
	 * @param snpId
	 * @return
	 */
	public static HashMap<String, Integer> getSNP_ProtocolCount(int snpId) {
		HashMap<String, Integer> res = new HashMap<String, Integer> ();
		HashSet <String> libs = getLibsContainingSNP(snpId);
		for (String l:libs){
			String protocol = getLibProtol(l);
			if (protocol == null){
				continue;
			}
			if (!res.containsKey(protocol)){
				res.put(protocol, 0);
			}
			res.put(protocol, res.get(protocol) + 1);
		}
		return res;
	}

	/**
	 * returns protocol by library name
	 * @param lib
	 * @return
	 */
	private static String getLibProtol(String lib) {
		
		String q = "select protocol from " + libraryTable + " where name = '" + lib + "'"; 
		ResultSet rs = psqlu.select_statement(q);
		String protocol = null;
		if (PSQLutils.do_next(rs)) {
			protocol = PSQLutils.get_field_String(rs, "protocol");
		}
		PSQLutils.close_resultset(rs);
		
		return protocol;
	}


	public static ArrayList<SNP> setSNPIdsByPos(ArrayList<SNP> snpList) {
		if (getSNPIDbyPos == null){
			createGetSNPIDbyPos();
		}
		for (int i=0; i<snpList.size(); i++) {		
			SNP s = snpList.get(i);
			PSQLutils.ps_set_param(getSNPIDbyPos, 1, s.get_chromosome());
			PSQLutils.ps_set_param(getSNPIDbyPos, 2, s.get_position());
			PSQLutils.ps_set_param(getSNPIDbyPos, 3, s.get_new_base());
			
			ResultSet id = PSQLutils.ps_get_resultset(getSNPIDbyPos);
			if (PSQLutils.do_next(id)){
				s.set_id(PSQLutils.get_field_Integer(id, "snp_id"));
			} else {
				//LB.debug("snp not found " + s.toString());
				s.set_id(-1);
			}
			PSQLutils.close_resultset(id);
			snpList.set(i, s);
		}
		
		return snpList;
	}

	public static int getSNPIdByPos(SNP s) {
		if (getSNPIDbyPos == null){
			createGetSNPIDbyPos();
		}

		int id = -1;
		PSQLutils.ps_set_param(getSNPIDbyPos, 1, s.get_chromosome());
		PSQLutils.ps_set_param(getSNPIDbyPos, 2, s.get_position());
		PSQLutils.ps_set_param(getSNPIDbyPos, 3, s.get_new_base());

		ResultSet rs = PSQLutils.ps_get_resultset(getSNPIDbyPos);
		if (PSQLutils.do_next(rs)){
			id = PSQLutils.get_field_Integer(rs, "snp_id");
		} 
		PSQLutils.close_resultset(rs);

		return id;

	}

	private static void create_psGetLibraryWithSNPid(){
		String ps = "select name, cancer from " + libraryTable + 
			" as l, observations as o where o.library_id = l.library_id and o.snp_id = ?";
		psGetLibraryWithSNPid = psqlu.ps_create(ps);

	}


	/**
	 * retrieve all the libraries (name only) that contain the snp with specified snpId
	 * @param snpId
	 * @return
	 */
	public static HashSet <Tuple <String, Boolean> > getLibrariesWithSnp(int snpId) {

		if (psGetLibraryWithSNPid == null){
			create_psGetLibraryWithSNPid();
		}
		
		HashSet  <Tuple <String, Boolean> > results = new HashSet <Tuple <String, Boolean> > ();
		
		PSQLutils.ps_set_param(psGetLibraryWithSNPid, 1, snpId);
		ResultSet rs = PSQLutils.ps_get_resultset(psGetLibraryWithSNPid);
		while (PSQLutils.do_next(rs)){
			results.add(new Tuple <String, Boolean> (PSQLutils.get_field_String(rs, "name"), 
					PSQLutils.get_field_Boolean(rs, "cancer")));
		}
		PSQLutils.close_resultset(rs);
		return results;
	}

	/**
	 * returns: <snp_id, <snp, <lib_name, cancer>, dbsnp_ids>
	 * @param libraryNames
	 * @param chromosome
	 * @param start
	 * @param end
	 * @param drop_negative_quality
	 * @return
	 */

	public static HashMap <Integer,Triplet <SNP, HashSet <Tuple<String, Boolean>>, String>> getSnpsInRegionInLibraries(HashSet <String> libraryNames, String chromosome,
			int start, int end,	boolean drop_negative_quality) {
		
		int []  libIds = new int [libraryNames.size()];
		
		int i = 0;
		for (String lib:libraryNames){
			libIds[i++] = getLibIdByName(lib);
		}
		
		return getSnpsInRegionInLibraries(libIds, chromosome, start, end, drop_negative_quality);
	}
	
	/**
	 * returns: <snp_id, <snp, <lib_name, cancer>, dbsnp_ids>
	 * @param library_ids
	 * @param chromosome
	 * @param start
	 * @param end
	 * @param drop_negative_quality
	 * @return
	 */
	public static HashMap <Integer, Triplet <SNP, HashSet <Tuple<String, Boolean>>, String>> getSnpsInRegionInLibraries(int[] library_ids, String chromosome,
			int start, int end,	boolean drop_negative_quality) {

		
		if (get_snps_ps_q3 == null) {
			create_get_snps_ps_q3(library_ids, drop_negative_quality);
		}
		
		PSQLutils.ps_set_param(get_snps_ps_q3, 1, chromosome );
		PSQLutils.ps_set_param(get_snps_ps_q3, 2, start );
		PSQLutils.ps_set_param(get_snps_ps_q3, 3, end );
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_snps_ps_q3);

		HashMap <Integer,Triplet <SNP, HashSet <Tuple<String, Boolean>>, String>> snpList = 
			new HashMap <Integer, Triplet <SNP, HashSet <Tuple<String, Boolean>>, String>> ();
		
		while (PSQLutils.do_next(rs1)) {
			int snp_id = PSQLutils.get_field_Integer(rs1, "snp_id");
			
			if (!snpList.containsKey(snp_id)) {
				HashSet <Tuple <String, Boolean>> libs = getLibrariesWithSnp(snp_id);
				int cancers = 0;
				int controls = 0;
				for (Tuple <String, Boolean> t:libs){
					if (t.get_second()){
						cancers ++;
					} else {
						controls ++;
					}
				}
				
				SNP snp = new SNP (PSQLutils.get_field_String(rs1, "chromosome"),
						PSQLutils.get_field_Integer(rs1, "position"),
						PSQLutils.get_field_String(rs1, "observed").charAt(0),
						PSQLutils.get_field_String(rs1, "canonical").charAt(0), 
						-1, -1, -1, -1, -1, -1, 
						snp_id, cancers, controls, -1);
				
				String ids = "";
				for (String id:getDBSNPIdsBySNPId(snp.get_id())){
					if (ids.length() == 0){
						ids = id;
					} else {
						ids += "," + id;
					}
				}
				snpList.put(snp_id, new Triplet <SNP, HashSet <Tuple<String, Boolean>>, String>(snp, libs, ids));
			} else {
				//int libId = PSQLutils.get_field_Integer(rs1, "library_id");
				//snpList.get(snp_id).get_second().add(getLibNameById(libId));
			}
		}

		
		return snpList;	
	}

	
	private static int getLibIdByName(String libName) {
		ResultSet rs = psqlu.select_statement("select library_id from library where name = '" + libName + "'");
		int id = -1;
		if (PSQLutils.do_next(rs)) {
			id = PSQLutils.get_field_Integer(rs,"library_id");
		}
		PSQLutils.close_resultset(rs);
		return id;
	}
	
	/**
	 * returns library ids that has the snp with snpId
	 * @param snpId
	 * @return
	 */
	public static HashSet <Integer> getLibIdsWithSNV(int snpId) {
		createGetLibIdsWithSNV();
		PSQLutils.ps_set_param(getLibIdsWithSNV, 1, snpId);
		ResultSet rs = PSQLutils.ps_get_resultset(getLibIdsWithSNV);
		HashSet <Integer> res = new HashSet <Integer> ();
		if (PSQLutils.do_next(rs)) {
			res.add(PSQLutils.get_field_Integer(rs,"library_id"));
		}
		PSQLutils.close_resultset(rs);
		return res;
	}
	
}
