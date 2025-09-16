package src.projects.MutationAnalysis.Utils;

import java.sql.ResultSet;
import java.util.ArrayList;

import src.lib.ioInterfaces.Log_Buffer;
import src.lib.objects.Tuple;
import src.projects.AnnotationDatabase.libs.PsqlAnnotationRetrieve;
import src.projects.AnnotationDatabase.objects.ClinicalRecords;
import src.projects.MutationAnalysis.objects.AnnotationSummary;
import src.projects.VariationDatabase.libs.PSQLutils;

/**
 * 
 * @author alirezak
 * @version 1.0
 */
public class AnnotationDButils {
	private static PSQLutils psqlu = null;
	private static Log_Buffer LB;
	private AnnotationDButils(){}
	private static PsqlAnnotationRetrieve psqlar; 
	
	public static void init(Log_Buffer lob, PSQLutils psqluVarDB) {
		LB = lob;
		psqlu = psqluVarDB;
		psqlar = new PsqlAnnotationRetrieve (LB, psqluVarDB);
		
	}

	public static boolean isInit(){
		return (psqlu != null);
	}
	
	public static Tuple<String, String> getBamFileLocation(String lib) {
		assert (psqlu != null);
		String q = "select file_location from library where name  = '" + lib + "'";
		ResultSet rs = psqlu.select_statement(q);
		if (PSQLutils.do_next(rs)){
			String fileLocation = PSQLutils.get_field_String(rs, "file_location");
			String indexFileLocation = fileLocation + ".bai";
			PSQLutils.close_resultset(rs);
			return new Tuple <String, String>  (fileLocation, indexFileLocation);
		}
		PSQLutils.close_resultset(rs);
		return null;
	}
	
	/**
	 * Sometimes there are multiple bam file for each chromosome for a library. libKey will be a combination of 
	 * libraryName and chromosome.
	 * Returns Tuple <libKey, Tuple <bamFile, bamIndexFile>> if there exists a working indexed bam file for lib, 
	 * otherwise returns null. 
	 * @param lib
	 * @param chromosome
	 * @return
	 */
	public static Tuple <String, Tuple <String, String>>  getBamFileLocation(String lib, String chromosome) {
		assert (psqlu != null);
		String q = "select * from library_bam_file_location where name  = '" + lib + "'";
		ResultSet rs = psqlu.select_statement(q);
		if (PSQLutils.do_next(rs)){
			if (!PSQLutils.get_field_Boolean(rs, "working")){
				PSQLutils.close_resultset(rs);
				return null;
			}
	
			String fileLocation = PSQLutils.get_field_String(rs, "file_location");
			String indexFileLocation = PSQLutils.get_field_String(rs, "index_file_location");
			PSQLutils.close_resultset(rs);
			return new Tuple <String, Tuple <String, String>>  ( lib, new Tuple <String, String> (fileLocation, indexFileLocation));
		}
		PSQLutils.close_resultset(rs);
		/**
		 * checking to see if lib_chromosome exists (i.e. there are separate bam files for the lib).
		*/
		q = "select * from library_bam_file_location where name  = '" + lib + "_chr"+chromosome+"'";
		rs = psqlu.select_statement(q);
		if (PSQLutils.do_next(rs)){
			if (!PSQLutils.get_field_Boolean(rs, "working")){
				PSQLutils.close_resultset(rs);
				return null;
			}
			PSQLutils.close_resultset(rs);			
			return new Tuple <String, Tuple <String, String> > ( lib+"_chr"+chromosome, 
					new Tuple <String, String> (PSQLutils.get_field_String(rs, "file_location"), 
												PSQLutils.get_field_String(rs, "indelx_file_location")));
		}
		PSQLutils.close_resultset(rs);
		
		return null;
	}

	public static ArrayList<AnnotationSummary> getAnnotationSummary(String chromosome, int start, int end, int extension) {
		return psqlar.retrieveAnnotationsSummary(chromosome, start, end, extension);
	}

	public static AnnotationSummary getAnnotationSummaryById(int annotId) {
		return psqlar.retrieveAnnotationsSummaryById(annotId);
	}

	public static ClinicalRecords getClinicalRecord(String lib){
		String q = "select * from clinical_data where library_name = '" + lib + "'";
		ResultSet rs = psqlu.select_statement(q);
		if (PSQLutils.do_next(rs)){
			
			ClinicalRecords cr = new ClinicalRecords(lib, PSQLutils.get_field_Integer(rs, "os_time"),
					PSQLutils.get_field_Integer(rs, "os_code"), PSQLutils.get_field_Integer(rs, "pfs_time"), 
					PSQLutils.get_field_Integer(rs, "pfs_code"));
			
			PSQLutils.close_resultset(rs);
			return cr;
		}
		
		return null;
	}

}
