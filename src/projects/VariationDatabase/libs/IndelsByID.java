package src.projects.VariationDatabase.libs;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.ArrayList;

import src.lib.objects.Indel;



/**
 * Class for retrieving indels in a specified region of the genome.
 * @author afejes
 * @version $Revision: 2972 $
 */
public class IndelsByID {
	
	private static PSQLutils psqlu = null;
	
	private static PreparedStatement get_insertions_ps_lib = null;
	private static PreparedStatement get_deletions_ps_lib = null;
	
	
	public IndelsByID(PSQLutils psqlutils) {		
		psqlu = psqlutils;
	}
	
	
	public void close() {
		if (get_insertions_ps_lib != null) {
			PSQLutils.ps_close(get_insertions_ps_lib);
		}
		if (get_deletions_ps_lib != null) {
			PSQLutils.ps_close(get_deletions_ps_lib);
		}
		psqlu = null;
	}
	
	
	
	/**
	 * Retrieve a list of libraries in which a given insertion is found.
	 */
	private static void create_get_libs_for_insertion(){
		String Query1 = "select distinct b.name from obs_ins as a, library as b where ins_id = ? " +
				"and a.library_id = b.library_id";
		get_insertions_ps_lib= psqlu.ps_create(Query1);
	}
	
	/**
	 * Retrieve a list of libraries in which a given snp is found.
	 */
	private static void create_get_libs_for_deletion(){
		String Query1 = "select distinct b.name from obs_del as a, library as b where del_id = ? " +
				"and a.library_id = b.library_id";
		get_deletions_ps_lib = psqlu.ps_create(Query1);
	}
	
	
	
	/**
	 * 
	 * @param indel_id
	 * @param type
	 * @return a list of all of the libraries in which the given snp is found.
	 */
	public static ArrayList<String> getIndels(int indel_id, char type) {
		ArrayList<String> i = new ArrayList<String>();
		if (type == Indel.DELETE) {
			i.addAll(getLibsDeletions(indel_id));
		} else if (type == Indel.INSERT) {
			i.addAll(getLibsInsertions(indel_id));
		} else {
			return null;
		}
		return i;
	}
	
	private static ArrayList<String> getLibsDeletions(int del_id) {
		ArrayList<String> i = new ArrayList<String>();
		if (get_deletions_ps_lib == null) {
			create_get_libs_for_deletion();
		}
		PSQLutils.ps_set_param(get_deletions_ps_lib, 1, del_id);		
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_deletions_ps_lib);
		while (PSQLutils.do_next(rs1)) {
			i.add(PSQLutils.get_field_String(rs1, 1));
		}	
		return i;
	}
	
		

	private static ArrayList<String> getLibsInsertions(int ins_id) {
		ArrayList<String> i = new ArrayList<String>();
		if (get_insertions_ps_lib == null) {
			create_get_libs_for_insertion();
		}
		PSQLutils.ps_set_param(get_insertions_ps_lib, 1, ins_id);
		ResultSet rs1 = PSQLutils.ps_get_resultset(get_insertions_ps_lib);
		while (PSQLutils.do_next(rs1)) {
			i.add(PSQLutils.get_field_String(rs1, 1));
		}	
		return i;
	}
	
	
	
	
}
