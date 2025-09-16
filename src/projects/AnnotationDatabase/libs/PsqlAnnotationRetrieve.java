package src.projects.AnnotationDatabase.libs;
import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.ArrayList;

import src.lib.ioInterfaces.Log_Buffer;
import src.projects.AnnotationDatabase.objects.AnnotationRecord;
import src.projects.MutationAnalysis.objects.AnnotationSummary;
import src.projects.VariationDatabase.libs.PSQLutils;

/**
 * Retrieve annotation records 
 * @author alirezak
 * @version 1.0
 */
public class PsqlAnnotationRetrieve {
	private static Log_Buffer LB = null;
	private static boolean display_version = true;
	private PSQLutils pr = null;
	private PreparedStatement ps_retrieve_annotations = null;
	private PreparedStatement ps_retrieve_annotations_summary = null;
	private PreparedStatement ps_retrieve_annotations_summary_by_id = null;
	
	public PsqlAnnotationRetrieve (Log_Buffer logbuffer, String psql_file, String dbName) {
		LB = logbuffer; 
		pr = new PSQLutils(LB, psql_file, dbName);	
	}


	public PsqlAnnotationRetrieve (Log_Buffer logbuffer, PSQLutils psqlu) {
		LB = logbuffer; 
		if (display_version) {
			LB.Version("Psql Junction Insert", "$Revision: 3083 $");
			display_version = false;
		}
		pr = psqlu;	
	}

	public void close() {
		pr.close();
		if (ps_retrieve_annotations != null) {
			PSQLutils.ps_close(ps_retrieve_annotations);
		}

	}
	
	
	private void create_ps_retrieve_annotations() {

		if (ps_retrieve_annotations  == null) {
			String psins = " select r.start_position, r.end_position, a.annotation_display_id, a.annotation_id, " +
						"a.annotation_attributes," +
						"ac.name as annotation_name, ac.description as annotation_description,  " +
						"sc.name as source_name, sc.description as source_description " +
						"from regions as r, annotations as a, " +
						"annotation_class as ac, source as sc where " +
						"r.chromosome = ? and r.end_position > ? and r.start_position < ? and " +
						"r.region_id=a.region_id and " +
						"a.annotation_class_id=ac.annotation_class_id and a.source_id=sc.source_id;";
			ps_retrieve_annotations = pr.ps_create(psins);
		} else {
			return;
		}
	}

	private void create_ps_retrieve_annotations_summary() {

		if (ps_retrieve_annotations_summary  == null) {
			String psins = " select a.annotation_display_id as display_id, a.annotation_id as id, " +
						"ac.name as name, r.chromosome, r.start_position, r.end_position " +
						"from regions as r, annotations as a, " +
						"annotation_class as ac, source as sc where " +
						"r.chromosome = ? and r.end_position > ? and r.start_position < ? and " +
						"r.region_id=a.region_id and " +
						"a.annotation_class_id=ac.annotation_class_id and a.source_id=sc.source_id;";
			ps_retrieve_annotations_summary = pr.ps_create(psins);
		} else {
			return;
		}
	}


	private void create_ps_retrieve_annotations_summary_by_id() {

		if (ps_retrieve_annotations_summary_by_id  == null) {
			String psins = " select a.annotation_display_id as display_id, a.annotation_id as id, " +
						"ac.name as name, r.chromosome, r.start_position, r.end_position " +
						"from regions as r, annotations as a, " +
						"annotation_class as ac, source as sc where " +
						"a.annotation_id = ? and " +
						"r.region_id=a.region_id and " +
						"a.annotation_class_id=ac.annotation_class_id and a.source_id=sc.source_id;";
			ps_retrieve_annotations_summary_by_id = pr.ps_create(psins);
		} else {
			return;
		}
	}


	public ArrayList <AnnotationRecord> retrieveAnnotations(String chr, int start, int end, int extension) {
		//final int EXTENSION = 5000;
		create_ps_retrieve_annotations();
		PSQLutils.ps_set_param(ps_retrieve_annotations, 1, chr);
		PSQLutils.ps_set_param(ps_retrieve_annotations, 2, start - extension);
		PSQLutils.ps_set_param(ps_retrieve_annotations, 3, end + extension);

		ResultSet rs = PSQLutils.ps_get_resultset(ps_retrieve_annotations);
		ArrayList <AnnotationRecord> res = new ArrayList <AnnotationRecord> ();
		/*
		select r.start_position, r.end_position, a.annotation_display_id, a.annotation_attributes," +
		"ac.name as annotation_name, ac.description as annotation_description,  " +
		"s.name as source_name, s.description as source_description" +
		*/
		while (PSQLutils.do_next(rs)) {
			int st = PSQLutils.get_field_Integer(rs, "start_position");
			int en = PSQLutils.get_field_Integer(rs, "end_position");
			String annName = PSQLutils.get_field_String(rs, "annotation_name");
			String annDesc = "ann_display_id:" + PSQLutils.get_field_String(rs, "annotation_display_id") + 
							"\tann_id:" +	PSQLutils.get_field_String(rs, "annotation_id") + 
							"\tsource_name:" + PSQLutils.get_field_String(rs, "source_name");
			PSQLutils.get_field_String(rs, 1);
			res.add(new AnnotationRecord(chr, st, en, annName, annDesc));
		}	


		if (res.size() == 0){
			return null;
		}
		return res;
	}
	

	public ArrayList <AnnotationSummary> retrieveAnnotationsSummary(String chr, int start, int end, int extension) {

		create_ps_retrieve_annotations_summary();
		PSQLutils.ps_set_param(ps_retrieve_annotations_summary, 1, chr);
		PSQLutils.ps_set_param(ps_retrieve_annotations_summary, 2, start - extension);
		PSQLutils.ps_set_param(ps_retrieve_annotations_summary, 3, end + extension);

		ResultSet rs = PSQLutils.ps_get_resultset(ps_retrieve_annotations_summary);
		ArrayList <AnnotationSummary> res = new ArrayList <AnnotationSummary> ();
		/*
		select r.start_position, r.end_position, a.annotation_display_id, a.annotation_attributes," +
		"ac.name as annotation_name, ac.description as annotation_description,  " +
		"s.name as source_name, s.description as source_description" +
		*/
		while (PSQLutils.do_next(rs)) {
			String annName = PSQLutils.get_field_String(rs, "name");
			String displayId = PSQLutils.get_field_String(rs, "display_id");
			int id = PSQLutils.get_field_Integer(rs, "id");
			int startP = PSQLutils.get_field_Integer(rs, "start_position");
			int endP = PSQLutils.get_field_Integer(rs, "end_position");
			String chrm = PSQLutils.get_field_String(rs, "chromosome");
			
			res.add(new AnnotationSummary(id, chrm, startP, endP, annName, displayId));
		}	
		PSQLutils.close_resultset(rs);
		/*
		if (res.size() == 0){
			return null;
		}
		*/
		return res;
	}


	public AnnotationSummary retrieveAnnotationsSummaryById(int annotId) {
		create_ps_retrieve_annotations_summary_by_id();
		
		PSQLutils.ps_set_param(ps_retrieve_annotations_summary_by_id, 1, annotId);

		ResultSet rs = PSQLutils.ps_get_resultset(ps_retrieve_annotations_summary_by_id);
		AnnotationSummary res = null;
		if (PSQLutils.do_next(rs)) {
			String annName = PSQLutils.get_field_String(rs, "name");
			String displayId = PSQLutils.get_field_String(rs, "display_id");
			int id = PSQLutils.get_field_Integer(rs, "id");
			int startP = PSQLutils.get_field_Integer(rs, "start_position");
			int endP = PSQLutils.get_field_Integer(rs, "end_position");
			String chrm = PSQLutils.get_field_String(rs, "chromosome");
			res = new AnnotationSummary(id, chrm, startP, endP, annName, displayId);
		}	
		PSQLutils.close_resultset(rs);
		return res;
	}

}
