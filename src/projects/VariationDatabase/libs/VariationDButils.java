package src.projects.VariationDatabase.libs;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;

import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.SNP;
import src.projects.VariationDatabase.objects.LibraryInfo;
import src.projects.VariationDatabase.objects.VariationRecord;

/**
 * 
 * @author alirezak
 * @version 1.0
 */
public class VariationDButils {
	private static PSQLutils psqlu = null;
	private static Log_Buffer LB;
	private VariationDButils(){}
	private static String sampleTable = "sample";
	private static String libraryTable = "library";
	
	private static PreparedStatement psGetLibraryWithSNPid = null;
	private static PreparedStatement psGetLibraryWithDELid = null;
	private static PreparedStatement psGetLibraryWithINSid = null;
	private static PreparedStatement psGetINSidByInfo = null;
	private static PreparedStatement psGetDELidByInfo = null;
	private static PreparedStatement psGetSNPInfoById = null;
	private static HashMap<String, Integer> libNameToIDMap;
	private static HashMap<Integer, String> libIDToNameMap;
	private static HashMap<String, Boolean> libNameToCancerFlag;

	private static void create_psGetSNPInfoById(){
		String ps = "select * from snp where snp_id = ?";
		psGetSNPInfoById = psqlu.ps_create(ps);
		
	}

	private static void create_psGetINSidByInfo(){
		String ps = "select ins_id from insertions where chromosome = ? and region_start = ? and region_end = ?";
		psGetINSidByInfo = psqlu.ps_create(ps);
		
	}
	
	private static void create_psGetDELidByInfo(){
		String ps = "select del_id from deletions where chromosome = ? and region_start = ? and region_end = ?";
		psGetDELidByInfo = psqlu.ps_create(ps);
	}

	private static void create_psGetLibraryWithSNPid(){
		String ps = "select name from " + libraryTable + 
			" as l, observations as o where o.library_id = l.library_id and o.snp_id = ?";
		psGetLibraryWithSNPid = psqlu.ps_create(ps);

	}

	private static void create_psGetLibraryWithDELid(){
		String ps = "select name from " + libraryTable + 
			" as l, obs_del as o where o.library_id = l.library_id and o.del_id = ?";
		psGetLibraryWithSNPid = psqlu.ps_create(ps);

	}

	private static void create_psGetLibraryWithINSid(){
		String ps = "select name from " + libraryTable + 
			" as l, obs_ins as o where o.library_id = l.library_id and o.ins_id = ?";
		psGetLibraryWithSNPid = psqlu.ps_create(ps);

	}

	public static void init(Log_Buffer lob, PSQLutils psqluVarDB) {
		LB = lob;
		psqlu = psqluVarDB;
		
	}

	public static boolean isCancerLibrary(String lib) throws Exception{
		if (libNameToCancerFlag == null){
			libNameToCancerFlag = new HashMap <String, Boolean> ();
			ResultSet rs = psqlu.select_statement("select cancer, name from " + libraryTable );
			while (PSQLutils.do_next(rs)){
				libNameToCancerFlag.put(PSQLutils.get_field_String(rs, "name"), PSQLutils.get_field_Boolean(rs, "cancer"));
			}
			PSQLutils.close_resultset(rs);
		}
		Boolean b = libNameToCancerFlag.get(lib);
		if (b != null){
			return b;
		}
		throw(new Exception());
	}
	
	public static HashSet<String> getControlLibs() {
		if (psqlu == null){
			return null;
		}
		
		String q = "Select name from " + libraryTable + " where cancer = false";
		ResultSet rs = psqlu.select_statement(q);
		HashSet <String> res = new HashSet <String> ();
		
		while (PSQLutils.do_next(rs)){
			res.add(PSQLutils.get_field_String(rs, "name"));
		}
		PSQLutils.close_resultset(rs);
		return res;
	}

	
	public static HashSet<String> getCancerLibs() {
		if (psqlu == null){
			return null;
		}
		
		String q = "Select name from " + libraryTable + " where cancer = true";
		ResultSet rs = psqlu.select_statement(q);
		HashSet <String> res = new HashSet <String> ();
		
		while (PSQLutils.do_next(rs)){
			res.add(PSQLutils.get_field_String(rs, "name"));
		}
		PSQLutils.close_resultset(rs);
		return res;
	}

	/**
	 * Returns the matching control library for the input cancer library if such library exists.
	 * @param lib
	 * @return
	 */
	public static String getMatchingControlLibrary(String lib) {
		String q = "select l2.name from " + libraryTable + " as l1," + libraryTable + " as l2, matched_normals as m " +
				"where l1.library_id = m.library_id_cancer and l1.name = '" + lib + "' and l2.library_id = m.library_id_normal";
		ResultSet rs = psqlu.select_statement(q);
		if (PSQLutils.do_next(rs)){
			String name = PSQLutils.get_field_String(rs, "name");
			PSQLutils.close_resultset(rs);
			return name;
		} 
		PSQLutils.close_resultset(rs);		
		return null;
	}

	/**
	 * Returns the matching cancer library for the input control library if such library exists.
	 * @param lib
	 * @return
	 */
	public static String getMatchingCancerLibrary(String lib) {
		String q = "select l2.name from " + libraryTable + " as l1," + libraryTable + " as l2, matched_normals as m " +
				"where l1.library_id = m.library_id_normal and l1.name = '" + lib + "' and l2.library_id = m.library_id_cancer";
		ResultSet rs = psqlu.select_statement(q);
		if (PSQLutils.do_next(rs)){
			String name = PSQLutils.get_field_String(rs, "name");
			PSQLutils.close_resultset(rs);
			return name;
		} 
		PSQLutils.close_resultset(rs);		
		return null;
	}


	/**
	 * Receives a control library lib and returns the cancer type of its matching tumor library if such library exists.
	 * @param lib
	 * @return
	 */
	public static String getMatchingCancerType(String lib) {
		String cancerLib = getMatchingCancerLibrary(lib);
		if (cancerLib == null){
			return null;
		}
		
		String q = "select tissue, type, sub_type, location from " + libraryTable + " as l, " + sampleTable + " as s " +
				"where l.sample_id = s.sample_id and l.name = '" + cancerLib + "'";
		ResultSet rs = psqlu.select_statement(q);
		if (PSQLutils.do_next(rs)){
			String s = PSQLutils.get_field_String(rs, "tissue") + "_" +
						PSQLutils.get_field_String(rs, "type") + "_" +
						PSQLutils.get_field_String(rs, "sub_type") + "_" +
						PSQLutils.get_field_String(rs, "location") ;
						PSQLutils.close_resultset(rs);
			return s;
		} 
		PSQLutils.close_resultset(rs);		
		return null;
	}

	/**
	 * Receives a cancer library lib and returns its cancer type.
	 * @param lib
	 * @return
	 */
	public static String getCancerType(String lib) {
		return getCancerType(lib, true);
	}
	
	/**
	 * Receives a cancer library lib and returns its cancer type.
	 * @param lib
	 * @param includeLocation the location of the tumor
	 * @return
	 */
	public static String getCancerType(String lib, boolean includeLocation) {
		String cancerLib = lib;
		try {
			if (!isCancerLibrary(lib)){
				cancerLib = getMatchingCancerLibrary(lib);
			}
		} catch (Exception e) {
			return null;
		}
		
		String q = "select tissue, type, sub_type, location from " + libraryTable + " as l, " + sampleTable + " as s " +
				"where l.sample_id = s.sample_id and l.name = '" + cancerLib + "'";
		ResultSet rs = psqlu.select_statement(q);
		if (PSQLutils.do_next(rs)){
			String s = PSQLutils.get_field_String(rs, "tissue") + "_" +
						PSQLutils.get_field_String(rs, "type") + "_" +
						PSQLutils.get_field_String(rs, "sub_type");
			if (includeLocation){
				s += "_" + PSQLutils.get_field_String(rs, "location");
			}
			PSQLutils.close_resultset(rs);
			return s;
		} 
		PSQLutils.close_resultset(rs);		
		return null;
	}

	/**
	 * Receives a cancer library lib and returns its cancer type.
	 * @param lib
	 * @return
	 */
	public static String getCancerTissueType(String lib) {
		String cancerLib = lib;
		try {
			if (!isCancerLibrary(lib)){
				cancerLib = getMatchingCancerLibrary(lib);
			}
		} catch (Exception e) {
			return null;
		}
		
		if (cancerLib == null){
			return null;
		}
		
		String q = "select tissue, type, sub_type, location from " + libraryTable + " as l, " + sampleTable + " as s " +
				"where l.sample_id = s.sample_id and l.name = '" + cancerLib + "'";
		ResultSet rs = psqlu.select_statement(q);
		if (PSQLutils.do_next(rs)){
			String s = PSQLutils.get_field_String(rs, "tissue") + "_" +
						PSQLutils.get_field_String(rs, "type");
			PSQLutils.close_resultset(rs);
			return s;
		} 
		PSQLutils.close_resultset(rs);		
		return null;
	}

	public static HashSet<String> getCancerTypeControlLibrary(String cancerType) {
		String q = "select l1.name as control_lib, l2.name as cancer_lib, s.tissue, s.type, s.sub_type, s.location from " + 
		libraryTable + " as l1," + 
		libraryTable + " as l2, " +
		"matched_normals as m, " + sampleTable + " as s " +
		"where l1.library_id = m.library_id_normal and l2.library_id = m.library_id_cancer and l2.sample_id = s.sample_id";
		ResultSet rs = psqlu.select_statement(q);
		HashSet <String> res = new HashSet <String> ();
		while (PSQLutils.do_next(rs)){
			String s = PSQLutils.get_field_String(rs, "tissue") + "_" +
			PSQLutils.get_field_String(rs, "type") + "_" +
			PSQLutils.get_field_String(rs, "sub_type");

			if (s.contains(cancerType)){
				res.add(PSQLutils.get_field_String(rs, "control_lib"));
			}
		} 
		PSQLutils.close_resultset(rs);		
		return res;
	}

	public static HashSet <String> getLibraryList() {
		if (psqlu == null){
			return null;
		}
		
		String q = "Select name from " + libraryTable;
		ResultSet rs = psqlu.select_statement(q);
		HashSet <String> res = new HashSet <String> ();
		
		while (PSQLutils.do_next(rs)){
			res.add(PSQLutils.get_field_String(rs, "name"));
		}
		PSQLutils.close_resultset(rs);
		return res;

	}

	public static HashSet<String> getCancerLibs(String cancerType) {
		HashSet <String> res = new HashSet <String> ();
		for (String lib:getCancerLibs()){
			String ct = getCancerType(lib);
			if (ct != null && ct.toLowerCase().contains(cancerType.toLowerCase())){
				res.add(lib);
			}
		}
		return res;
	}

	public static HashMap<String, HashSet<String>> getCancerControlLibsTypeMap(boolean cancer) {
		HashMap <String, HashSet<String>> res = new HashMap<String, HashSet<String>> ();
		HashSet <String> libSet = null;
		if (cancer) {
			libSet = getCancerLibs();
			for (String lib:libSet){
				String ct = getCancerTissueType(lib);
				if (ct == null){
					ct = "unknown";
				}
				
				if (ct.toLowerCase().contains("lymphoma")){
					ct = "lymphoma";
				} else if (ct.toLowerCase().contains("leukemia")){
					ct = "leukemia";
				} else if (ct.toLowerCase().contains("neuroblastoma")){
					ct = "neuroblastoma";
				} else if (ct.toLowerCase().contains("ovary")){
					ct = "ovary";
				} else if (ct.toLowerCase().contains("breast")){
					ct = "breast";
				} else if (ct.toLowerCase().contains("lung")){
					ct = "lung";
				} else if (ct.toLowerCase().contains("skin")){
					ct = "skin";
				} else if (ct.toLowerCase().contains("nerve")){
					ct = "nerve";
				} else if (ct.toLowerCase().contains("prostate")){
					ct = "prostate";
				} else if (ct.toLowerCase().contains("liver")){
					ct = "liver";
				} else if (ct.toLowerCase().contains("kidney")){
					ct = "kidney";
				} else {
					ct = "others";
				}
				
				if (!res.containsKey(ct)){
					res.put(ct, new HashSet <String> ());
				}
				
				res.get(ct).add(lib);
			}

		} else {
			for (String lib:getControlLibs()){
				String ct = "others";
				if (lib.startsWith("NA")){
					ct = "1000Genome";
				}			
				if (!res.containsKey(ct)){
					res.put(ct, new HashSet <String> ());
				}
				
				res.get(ct).add(lib);
			}

		}
		
		
		return res;
	}


	public static String getProtocol(String lib) {
		if (psqlu == null){
			return null;
		}
		
		ResultSet rs = psqlu.select_statement( "Select protocol from " + libraryTable + " where name = '" + lib + "'");		
		if (PSQLutils.do_next(rs)){
			String p = PSQLutils.get_field_String(rs, "protocol");
			PSQLutils.close_resultset(rs);
			return p;
		}
		PSQLutils.close_resultset(rs);
		return "unknown";
	}

	public static boolean isSNPCalledInLibrary(String lib, int snpId) {

		if (lib == null){
			return false;
		}
		ResultSet rs = psqlu.select_statement( "select name from " + libraryTable + 
				" as l, observations as o where o.library_id = l.library_id and o.snp_id = " + snpId);
		while (PSQLutils.do_next(rs)){
			if (lib.contentEquals(PSQLutils.get_field_String(rs, "name"))){
				PSQLutils.close_resultset(rs);
				return true;
			}
		}
		PSQLutils.close_resultset(rs);
		return false;
	}

	/**
	 * returns all the libraries with specified protocol 
	 * @param protocol
	 * @return
	 */

	public static HashSet<String> getLibrariesByProtocol(String protocol) {
		
		HashSet <String> results = new HashSet <String> ();
		for (String lib:getLibraryList()){
			if (getProtocol(lib).toLowerCase().contains(protocol.toLowerCase())){
				results.add(lib);
			}
		}
		
		return results;
	}

	/**
	 * Returns all the libraries with specified protocol, if protocol is null returns all cancer libs; 
	 * @param protocol
	 * @return
	 */

	public static HashSet<String> getCancerLibrariesByProtocol(String protocol) {
		
		HashSet <String> results = new HashSet <String> ();
		for (String lib:getCancerLibs()){
			if (protocol == null || protocol.length() == 0 || getProtocol(lib).toLowerCase().contains(protocol.toLowerCase())){
				results.add(lib);
			}
		}
		
		return results;
	}

	/**
	 * returns all the cancer libraries of type "cancerType" and "protocol"
	 * @param protocol
	 * @param cancerType
	 * @return
	 */
	
	public static HashSet<String> getLibrariesByProtocolAndCancerType(String protocol, String cancerType) {
		
		HashSet <String> results = new HashSet <String> ();
		for (String lib:getCancerLibs(cancerType)){
			if (protocol == null || getProtocol(lib).toLowerCase().contains(protocol.toLowerCase())){
				results.add(lib);
			}
		}
		
		return results;
	}

	/**
	 * Returns a list of samples with protocol and cancer type from libInfoFile
	 * @param protocol
	 * @param cancerType
	 * @param libInfoFile
	 * @return
	 */
	public static HashSet <String> getLibrariesByProtocolAndCancerType(String protocol, String cancerType, String libInfoFile) {
		/**
		 * format:
		 * lib_name:cacner:protocol:type:bam_file	matched_libs:cancer:protocol:type:bam_file ...
		 */
		FileIn in = new FileIn (LB, libInfoFile, "\t", false);
		HashSet <String> res = new HashSet <String> ();
		String [] line = null;
		
		while ((line = in.get_next())!=null){
			String [] ll = line[0].split(":");
			if (ll[1].equals("cancer") && ll[2].toUpperCase().contains(protocol.toUpperCase()) && ll[3].toUpperCase().contains(cancerType.toUpperCase())){
				res.add(ll[0]);
			}
		}
		in.close();
		return res;
	}

	/**
	 * returning all the libraries that come from the same sample as lib (whether normal or cancer).
	 * @param lib
	 * @return
	 */
	public static HashSet <String> getMatchingLibraries(String lib) {
		
		/**
		 * There are 91 unrelated samples with AML04 original_source_name. This is to exclude them.
		 */
		ResultSet rs = psqlu.select_statement("select sample_id from " + sampleTable + " where original_source_name = 'AML04'");
		int aml04SampleId = -1;
		if (PSQLutils.do_next(rs)){
			aml04SampleId = PSQLutils.get_field_Integer(rs, "sample_id");
		}
		
		PSQLutils.close_resultset(rs);

		
		String q = "select l2.name from " + libraryTable + " as l1, " + libraryTable + " as l2" +  
					" where l1.sample_id = l2.sample_id and l1.library_id != l2.library_id " +
							"and l1.sample_id > 0 and l1.name = '" + lib + "'" + " and l1.sample_id != " + aml04SampleId;
		
		HashSet <String> res = new HashSet <String> ();
		rs = psqlu.select_statement(q);
		int cancers = 0;
		int controls = 0;
		while (PSQLutils.do_next(rs)){

			String name = PSQLutils.get_field_String(rs, "name");
			boolean isCancer = false;

			try {
				isCancer = isCancerLibrary(name);
			} catch (Exception e) {
				// ESCA-JAVA0265:
				e.printStackTrace();
			}
			
			if(isCancer && cancers < 3){
				res.add(name);
				cancers ++;
			} else if(!isCancer && controls < 3){
				res.add(name);
				controls ++;				
			}
			if(cancers >= 3 && controls >= 3){
				break;
			}
		} 
		
		PSQLutils.close_resultset(rs);
		
		//adding the matched controls from the matched_normal table
		q = "select l2.name from " + libraryTable + " as l1," + libraryTable + " as l2, matched_normals as m " +
			"where l1.library_id = m.library_id_cancer and l1.name = '" + lib + "' and l2.library_id = m.library_id_normal";
		rs = psqlu.select_statement(q);
		while (PSQLutils.do_next(rs)){
			String name = PSQLutils.get_field_String(rs, "name");
			if (!res.contains(name)){
				res.add(name);
			}
		} 
		PSQLutils.close_resultset(rs);		

		return res;
	}
	
	
	public static SNP getSNPInfoById(int id){
		if (psGetSNPInfoById== null){
			create_psGetSNPInfoById();
		}
		
		PSQLutils.ps_set_param(psGetSNPInfoById, 1, id);
		ResultSet rs = PSQLutils.ps_get_resultset(psGetSNPInfoById);
		SNP s = null;
		while (PSQLutils.do_next(rs)){
			s = new SNP (PSQLutils.get_field_String(rs, "chromosome"),
					PSQLutils.get_field_Integer(rs, "position"),  
					PSQLutils.get_field_String(rs, "observed").charAt(0), PSQLutils.get_field_String(rs, "canonical").charAt(0), -1, -1, -1, -1, -1, -1, id, -1, -1, -1);
		}
		PSQLutils.close_resultset(rs);
		return s;
	}

	/**
	 * returns the snp id by its information
	 * @param chr
	 * @param position
	 * @param canonical
	 * @param obs
	 * @return
	 */
	public static int getSNPIdByInfo(String chr, int position, char canonical, char obs){
		String q = "select snp_id from snp where chromosome = '" + chr +"' and " +
				"position = " + position + " and canonical ='" + canonical + "' and observed = '" + obs  + "'";
		ResultSet rs = psqlu.select_statement(q);
		int snpId = -1;
		if (PSQLutils.do_next(rs)){
			snpId = PSQLutils.get_field_Integer(rs, "snp_id");
		}
		PSQLutils.close_resultset(rs);
		return snpId;
	}

	public static HashSet<String> getLibrariesWithSnp(VariationRecord var) {

		if (var.getType() == VariationRecord.SNP_CLASS){
			int snpId = getSNPIdByInfo(var.getChr(), var.getStart(), var.getRef().charAt(0), var.getObs().charAt(0));
			if (snpId > 0) {
				return getLibrariesWithSnp(snpId); 
			}
		}
		return null;
	}

	public static ArrayList <LibraryInfo> getCancerLibraryRecordsWithSnp(int snpId) {

		ArrayList <LibraryInfo> results = new ArrayList <LibraryInfo> ();
		ResultSet rs = psqlu.select_statement( "select name from " + libraryTable + 
				" as l, observations as o where o.library_id = l.library_id and l.cancer = true and o.snp_id = " + snpId);
		while (PSQLutils.do_next(rs)){
			results.add(getLibraryRecord(PSQLutils.get_field_String(rs, "name")));
		}
		PSQLutils.close_resultset(rs);
		return results;
	}

	/**
	 * retrieve all the libraries (name only) that contain the snp with specified snpId
	 * @param snpId
	 * @return
	 */
	public static HashSet <String> getLibrariesWithSnp(int snpId) {

		if (psGetLibraryWithSNPid == null){
			create_psGetLibraryWithSNPid();
		}
		
		HashSet  <String> results = new HashSet <String> ();
		
		PSQLutils.ps_set_param(psGetLibraryWithSNPid, 1, snpId);
		ResultSet rs = PSQLutils.ps_get_resultset(psGetLibraryWithSNPid);
		while (PSQLutils.do_next(rs)){
			results.add(PSQLutils.get_field_String(rs, "name"));
		}
		PSQLutils.close_resultset(rs);
		return results;
	}

	/**
	 * retrieve all the libraries that contain the snp with specified snpId
	 * @param snpId
	 * @return
	 */
	public static ArrayList <LibraryInfo> getLibraryRecordsWithSnp(int snpId) {

		if (psGetLibraryWithSNPid == null){
			create_psGetLibraryWithSNPid();
		}
		
		ArrayList <LibraryInfo> results = new ArrayList <LibraryInfo> ();
		
		PSQLutils.ps_set_param(psGetLibraryWithSNPid, 1, snpId);
		ResultSet rs = PSQLutils.ps_get_resultset(psGetLibraryWithSNPid);
		while (PSQLutils.do_next(rs)){
			results.add(getLibraryRecord(PSQLutils.get_field_String(rs, "name")));
		}
		PSQLutils.close_resultset(rs);
		return results;
	}

	/**
	 * retrieve all the libraries (name only) that contain the deletion with specified delId
	 * @param ids
	 * @return
	 */
	public static HashSet <String> getLibrariesWithDEL(ArrayList<Integer> ids) {

		if (psGetLibraryWithDELid == null){
			create_psGetLibraryWithDELid();
		}
		
		HashSet <String>  results = new HashSet <String> ();
		
		for (int id:ids){
			PSQLutils.ps_set_param(psGetLibraryWithDELid, 1, id);
			ResultSet rs = PSQLutils.ps_get_resultset(psGetLibraryWithDELid);
			while (PSQLutils.do_next(rs)){
				results.add(PSQLutils.get_field_String(rs, "name"));
			}
			PSQLutils.close_resultset(rs);
		}
		return results;
	}

	/**
	 * retrieve all the libraries (name only) that contain the insertion with specified insId
	 * @param ids
	 * @return
	 */
	public static HashSet <String> getLibrariesWithINS(ArrayList<Integer> ids) {

		if (psGetLibraryWithINSid == null){
			create_psGetLibraryWithINSid();
		}
		
		HashSet <String> results = new HashSet <String>();
		
		for (int id:ids){
			PSQLutils.ps_set_param(psGetLibraryWithINSid, 1, id);
			ResultSet rs = PSQLutils.ps_get_resultset(psGetLibraryWithINSid);
			while (PSQLutils.do_next(rs)){
				results.add(PSQLutils.get_field_String(rs, "name"));
			}
			PSQLutils.close_resultset(rs);
		}
		return results;
	}


	/**
	 * retrieve all the libraries that contain the deletion with specified delId
	 * @param ids
	 * @return
	 */
	public static ArrayList <LibraryInfo> getLibraryRecordsWithDEL(ArrayList<Integer> ids) {

		if (psGetLibraryWithDELid == null){
			create_psGetLibraryWithDELid();
		}
		
		ArrayList <LibraryInfo> results = new ArrayList <LibraryInfo> ();
		
		for (int id:ids){
			PSQLutils.ps_set_param(psGetLibraryWithDELid, 1, id);
			ResultSet rs = PSQLutils.ps_get_resultset(psGetLibraryWithDELid);
			while (PSQLutils.do_next(rs)){
				results.add(getLibraryRecord(PSQLutils.get_field_String(rs, "name")));
			}
			PSQLutils.close_resultset(rs);
		}
		return results;
	}

	/**
	 * retrieve all the libraries that contain the insertion with specified insId
	 * @param ids
	 * @return
	 */
	public static ArrayList <LibraryInfo> getLibraryRecordsWithINS(ArrayList<Integer> ids) {

		if (psGetLibraryWithINSid == null){
			create_psGetLibraryWithINSid();
		}
		
		ArrayList <LibraryInfo> results = new ArrayList <LibraryInfo> ();
		
		for (int id:ids){
			PSQLutils.ps_set_param(psGetLibraryWithINSid, 1, id);
			ResultSet rs = PSQLutils.ps_get_resultset(psGetLibraryWithINSid);
			while (PSQLutils.do_next(rs)){
				results.add(getLibraryRecord(PSQLutils.get_field_String(rs, "name")));
			}
			PSQLutils.close_resultset(rs);
		}
		return results;
	}

	
	public static ArrayList <LibraryInfo> getLibraryRecordsWithVariation(VariationRecord var) {

		if (var.getType() == VariationRecord.SNP_CLASS){	
			int snpId = var.getId();
			if (snpId <= 0 ){
				snpId = getSNPIdByInfo(var.getChr(), var.getStart(), var.getRef().charAt(0), var.getObs().charAt(0));
			}
			if (snpId > 0) {
				return getLibraryRecordsWithSnp(snpId); 
			}
		} else if (var.getType() == VariationRecord.INDEL_CLASS_DELETION){
			ArrayList <Integer> ids = getDELIdByInfo(var.getChr(), var.getStart(), var.getEnd());
			
			if (ids != null && ids.size() != 0) {
				return getLibraryRecordsWithDEL(ids); 
			}
			
		} else if (var.getType() == VariationRecord.INDEL_CLASS_DELETION){
			ArrayList <Integer> ids = getINSIdByInfo(var.getChr(), var.getStart(), var.getEnd());
			
			if (ids != null && ids.size() != 0) {
				return getLibraryRecordsWithINS(ids); 
			}
		} 
		return null;
	}

	public static HashSet <String> getLibrariesWithVariation(VariationRecord var) {

		if (var.getType() == VariationRecord.SNP_CLASS){	
			int snpId = var.getId();
			if (snpId <= 0 ){
				snpId = getSNPIdByInfo(var.getChr(), var.getStart(), var.getRef().charAt(0), var.getObs().charAt(0));
			}
			if (snpId > 0) {
				return getLibrariesWithSnp(snpId); 
			}
		} else if (var.getType() == VariationRecord.INDEL_CLASS_DELETION){
			ArrayList <Integer> ids = getDELIdByInfo(var.getChr(), var.getStart(), var.getEnd());
			
			if (ids != null && ids.size() != 0) {
				return getLibrariesWithDEL(ids); 
			}
			
		} else if (var.getType() == VariationRecord.INDEL_CLASS_DELETION){
			ArrayList <Integer> ids = getINSIdByInfo(var.getChr(), var.getStart(), var.getEnd());
			
			if (ids != null && ids.size() != 0) {
				return getLibrariesWithINS(ids); 
			}
		} 
		return null;
	}

	private static ArrayList<Integer> getDELIdByInfo(String chr, int start,
			int end) {
		if (psGetDELidByInfo == null){
			create_psGetDELidByInfo();
		}
		
		ArrayList <Integer> results = new ArrayList <Integer> ();
		PSQLutils.ps_set_param(psGetDELidByInfo, 1, chr);
		PSQLutils.ps_set_param(psGetDELidByInfo, 2, start);
		PSQLutils.ps_set_param(psGetDELidByInfo, 3, end);

		ResultSet rs = PSQLutils.ps_get_resultset(psGetDELidByInfo );
		while (PSQLutils.do_next(rs)){
			results.add(PSQLutils.get_field_Integer(rs, "del_id"));
		}
		PSQLutils.close_resultset(rs);
		return results;
	}

	private static ArrayList<Integer> getINSIdByInfo(String chr, int start,
			int end) {
		if (psGetINSidByInfo == null){
			create_psGetINSidByInfo();
		}
		
		ArrayList <Integer> results = new ArrayList <Integer> ();
		PSQLutils.ps_set_param(psGetINSidByInfo, 1, chr);
		PSQLutils.ps_set_param(psGetINSidByInfo, 2, start);
		PSQLutils.ps_set_param(psGetINSidByInfo, 3, end);
		ResultSet rs = PSQLutils.ps_get_resultset(psGetINSidByInfo);
		while (PSQLutils.do_next(rs)){
			results.add(PSQLutils.get_field_Integer(rs, "ins_id"));
		}
		PSQLutils.close_resultset(rs);
		return results;
	}


	public static ArrayList <LibraryInfo> getCancerLibraryRecordsWithSnp(VariationRecord var) {

		if (var.getType() == VariationRecord.SNP_CLASS){
			int snpId = var.getId();
			if(snpId <=0 ){
				snpId = getSNPIdByInfo(var.getChr(), var.getStart(), var.getRef().charAt(0), var.getObs().charAt(0));
			}
			if (snpId > 0) {
				return getCancerLibraryRecordsWithSnp(snpId); 
			}
		}
		return null;
	}

	public static ArrayList <LibraryInfo> getControlLibraryRecordsWithSnp(int snpId) {

		ArrayList <LibraryInfo> results = new ArrayList <LibraryInfo> ();
		ResultSet rs = psqlu.select_statement( "select name from " + libraryTable + 
				" as l, observations as o where o.library_id = l.library_id and l.cancer = false and o.snp_id = " + snpId);
		while (PSQLutils.do_next(rs)){
			results.add(getLibraryRecord(PSQLutils.get_field_String(rs, "name")));
		}
		PSQLutils.close_resultset(rs);
		return results;
	}

	public static ArrayList <LibraryInfo> getControlLibraryRecordsWithSnp(VariationRecord var) {

		if (var.getType() == VariationRecord.SNP_CLASS){
			int snpId = getSNPIdByInfo(var.getChr(), var.getStart(), var.getRef().charAt(0), var.getObs().charAt(0));
			if (snpId > 0) {
				return getControlLibraryRecordsWithSnp(snpId); 
			}
		}
		return null;
	}


	public static LibraryInfo getLibraryRecord(String libName){
		
		boolean cancer = true;
		try {
			cancer = isCancerLibrary(libName);
		} catch (Exception e) {
			cancer = true;
		}
		return new LibraryInfo(libName, getProtocol(libName), getCancerType(libName), cancer); 
	}

	
	/**
	 * returns the sample id given the library name
	 * @param libName
	 * @return
	 */
	public static String getSampleId(String libName){
		String q = "select sample_id from " + libraryTable + " where name = '" + libName + "'";
		ResultSet rs = psqlu.select_statement(q);
		String sampleId = null;
		if (PSQLutils.do_next(rs)){
			sampleId = PSQLutils.get_field_String(rs, "sample_id");
		}
		PSQLutils.close_resultset(rs);
		return sampleId;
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

	/**
	 * returns a mapping between library name and its cancer type (i.e. HS4700 -> lymphoma)
	 * @param protocol
	 * @param cancerGroupNames : the target types of cancers (eg. lymphoma, leukemia, etc)
	 * @return
	 */
	public static HashMap <String, String> getLibraryCancerTypeMap (String protocol, HashSet <String> cancerGroupNames){
		HashMap <String, String> libraryCancerGroupMap = new HashMap <String, String> ();
		ArrayList <String> targetLibs = new ArrayList <String> ();
		
		String q = "SELECT name, protocol FROM " + libraryTable +  " WHERE cancer=true";
		
		ResultSet rs = psqlu.select_statement(q);
		while (PSQLutils.do_next(rs)){
			String p = PSQLutils.get_field_String(rs, "protocol");
			if (p != null && p.toLowerCase().contains(protocol.toLowerCase())){
				targetLibs.add(PSQLutils.get_field_String(rs, "name"));	
			}
		}

		PSQLutils.close_resultset(rs);
		for (String lib:targetLibs){
			q = "SELECT tissue, type, sub_type, location FROM " + sampleTable + " as s, " + libraryTable + " as l WHERE " +
			"l.sample_id = s.sample_id and l.name = '" + lib + "'";
			rs = psqlu.select_statement(q);
			int count = 0;
			while (PSQLutils.do_next(rs)){
				if (count > 0){
					LB.error("There are more than one sample asscociated with library " + lib);
					LB.die();
				}
				count ++;		
				String tissue = PSQLutils.get_field_String(rs, "tissue");
				String type = PSQLutils.get_field_String(rs, "type");
				String subType = PSQLutils.get_field_String(rs, "sub_type");
				//LB.debug(lib + " sample info:" + tissue + "\t" + type + "\t" + subType);
				if (cancerGroupNames.contains(tissue)){
					libraryCancerGroupMap.put(lib, tissue);
				} else if (cancerGroupNames.contains(type)){
					libraryCancerGroupMap.put(lib, type);
				} else if (cancerGroupNames.contains(subType)){
					libraryCancerGroupMap.put(lib, subType);
				} else {
					//LB.warning("The library " + lib + " does not belong to target cancer group (Skipped)");
				}	
			}
			PSQLutils.close_resultset(rs);
		}
		//maps cancer group to its library list (i.e. lymphoma -> HS308, HS03894, HS2578,...)
		return libraryCancerGroupMap;
	}

	/**
	 * returns library ids for given library names 
	 * @param libNames
	 * @return
	 */
	public static HashSet<Integer> getLibraryIDByName(HashSet<String> libNames) {
		HashSet <Integer> res = new HashSet <Integer> ();
		for (String l:libNames){
			String q = "SELECT library_id FROM " + libraryTable + " WHERE name = '" + l + "'";
			ResultSet rs = psqlu.select_statement(q);
			if (PSQLutils.do_next(rs)){
				res.add(PSQLutils.get_field_Integer(rs, "library_id"));
			} else {
				res.add(-1);
			}
			PSQLutils.close_resultset(rs);
		}
		return res;
	}

	/**
	 * returns library ids for given library name 
	 * @param libNames
	 * @return
	 */
	public static int getLibraryIDByName(String libName) {
		if (libNameToIDMap == null){
			libNameToIDMap = new HashMap <String, Integer> ();
			String q = "SELECT name, library_id FROM " + libraryTable ;
			ResultSet rs = psqlu.select_statement(q);
			while(PSQLutils.do_next(rs)){
				libNameToIDMap.put(PSQLutils.get_field_String(rs, "name"), PSQLutils.get_field_Integer(rs, "library_id"));
			} 
			PSQLutils.close_resultset(rs);
		}
		Integer id = libNameToIDMap.get(libName);
		if (id != null){
			return id;
		}
		return -1;
	}

	/**
	 * returns library name for given library id 
	 * @param libNames
	 * @return
	 */
	public static String getLibraryNameById(int libId) {
		if (libIDToNameMap == null){
			libIDToNameMap = new HashMap <Integer, String> ();
			String q = "SELECT name, library_id FROM " + libraryTable ;
			ResultSet rs = psqlu.select_statement(q);
			while(PSQLutils.do_next(rs)){
				libIDToNameMap.put(PSQLutils.get_field_Integer(rs, "library_id"), PSQLutils.get_field_String(rs, "name"));
			} 
			PSQLutils.close_resultset(rs);
		}
		return (libIDToNameMap.get(libId));
	}

	public static HashMap<String, String> getLibProtocols() {
		
		HashMap<String, String> res = new HashMap<String, String> ();
		String q = "SELECT name, protocol FROM " + libraryTable;
		ResultSet rs = psqlu.select_statement(q);
		while (PSQLutils.do_next(rs)){
			res.put(PSQLutils.get_field_String(rs, "name"), PSQLutils.get_field_String(rs, "protocol"));
		} 
		PSQLutils.close_resultset(rs);
		return res;
	}

	public static boolean ready() {
		return 	LB != null && psqlu != null;
 	}

	/**
	 * Returns true if there is at least one snv in the lib in the database. (to check whether the snv's of a library have been imported)
	 * @param lib
	 * @return
	 */
	public static boolean SNVexistInLibrary(String lib){
	
		ResultSet rs = psqlu.select_statement("select library_id from library where name ='" + lib + "'");
		int libraryId = 0;
		if (PSQLutils.do_next(rs)){
			libraryId = PSQLutils.get_field_Integer(rs, "library_id");
			PSQLutils.close_resultset(rs);
		} else {
			PSQLutils.close_resultset(rs);
			return false;
		}
		rs = psqlu.select_statement("select snp_id from observations where library_id = " + libraryId + " limit 1");
		if (PSQLutils.do_next(rs)){
			PSQLutils.close_resultset(rs);
			return true;
		}
		return false;
	}
}
