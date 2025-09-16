package src.projects.VariationDatabase.Util.Threads;

import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.util.Vector;

import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;


// ESCA-JAVA0100: ignoring.
// ESCA-JAVA0136: ignore "too many methods" warning.
/**
 * @version $Revision: 2530 $
 * @author
 */
public class FixCanonicalBaseThreaded implements Runnable {

	
	
	static int count = 0;
	static int ch_gen_name = 0;
	static int deleted = 0;
	
	static int threads_running = 0;
	
	protected Vector<Integer> buffer = null;
	private PSQLutils db = null;
	private PreparedStatement ps_i1 = null;
	private PreparedStatement ps1 = null;
	private PreparedStatement ps_co = null;
	private PreparedStatement ps_ca = null;
	private PreparedStatement ps_u1 = null;
	private PreparedStatement ps_u2 = null;
	private PreparedStatement ps_d1 = null;
	private PreparedStatement ps_u3 = null;
	
	private static String new_base = null;
	private static String old_gen = null;
	
	private boolean terminate = false;

	private static Log_Buffer LB = null;
	private final int threadNo;
	
	
	// ESCA-JAVA0138: Ignore too many parameters warning.
	public FixCanonicalBaseThreaded(Log_Buffer logbuffer, String const_file, String database, int threadnum, 
			String old_base_name, String new_base_name) {
		db = new PSQLutils(logbuffer, const_file, database);
		LB = logbuffer;
		threadNo = threadnum;
		threads_running += 1;
		
		if (new_base == null) {	new_base = new_base_name; }
		if (old_gen == null) {	old_gen = old_base_name; }

		String Q1 = "select position, chromosome, observed from snp where snp_id = ?";
		String Q2 = "select * from snp where canonical = ? and position = ? and chromosome = ? and observed = ?";
		
		String QC_O = "select count(snp_id) from observations where snp_id = ?";
		String QC_A = "select count(snp_id) from annotation where snp_id = ?";
		
		String Q3 = "update observations set snp_id = ? where snp_id = ?";
		String Q4 = "update annotation set snp_id = ? where snp_id = ?";
		String Q5 = "delete from snp where snp_id = ?";
		String Q6 = "update snp set canonical = ? where snp_id = ?";
		
		ps_i1 = db.ps_create(Q1); 
		ps1   = db.ps_create(Q2); 
		
		ps_co   = db.ps_create(QC_O);
		ps_ca   = db.ps_create(QC_A);
		
		ps_u1 = db.ps_create(Q3); 
		ps_u2 = db.ps_create(Q4); 
		ps_d1 = db.ps_create(Q5); 
		ps_u3 = db.ps_create(Q6); 
			
		buffer = new Vector<Integer>();
	}

	/**
	 * 
	 * @return true if there are more messages, else: false
	 */
	public boolean has_ids() {
		synchronized (buffer) {
			if (buffer.size() == 0) {
				return false;
			}
		}
		return true;
	}

	
	public int pending() {
		return buffer.size();
	}
	
	
	
	/**
	 * 
	 * @param id
	 */
	public void new_id(int id) {
		buffer_id(id);
	}

	private void buffer_id(int id) {
		synchronized (buffer) {
			buffer.add(id);
			buffer.notifyAll();
		}
	}

	/**
	 * 
	 */
	// ESCA-JAVA0266:
	public void run() {
		while (!terminate) {
			try {
				synchronized (buffer) {
					buffer.wait();
				}
			} catch (InterruptedException e) {
				System.out.println("Something went bad in the wait state.");
				System.out.println(e.getMessage());
			}
			if (this.has_ids()) {
				clear_buffer();
			}
		}
		shutdown();
	}


	/**
	 * 
	 */
	private void clear_buffer() {
		while (this.has_ids()) {
			int snp_id = -1;
			synchronized (buffer) {
				snp_id = buffer.remove(0);
			}
			
			//LB.notice("Thread " + threadNo + " Processing SNP_id = " + snp_id);
			
			
			PSQLutils.ps_set_param(ps_i1, 1, snp_id);		//use snp_id to get information about the snp. 
			ResultSet rs1 = PSQLutils.ps_get_resultset(ps_i1);
			count += 1;
			
			PSQLutils.do_next(rs1);							//move to first record.  There can't be more than one.
			int position = PSQLutils.get_field_Integer(rs1, "position");
			String chromosome = PSQLutils.get_field_String(rs1, "chromosome");
			char observed = PSQLutils.get_field_String(rs1, "observed").charAt(0);
			PSQLutils.close_resultset(rs1);
			
			/* use information to update or modify. */
			PSQLutils.ps_set_param(ps1, 1, new_base);		//look for rows to update.
			PSQLutils.ps_set_param(ps1, 2, position);
			PSQLutils.ps_set_param(ps1, 3, chromosome);
			PSQLutils.ps_set_param(ps1, 4, observed);
			ResultSet rs2 = PSQLutils.ps_get_resultset(ps1);
			
			if (PSQLutils.do_next(rs2)) {
				int new_snp_id = PSQLutils.get_field_Integer(rs2, "snp_id");

				PSQLutils.ps_set_param(ps_co, 1, snp_id);
				int snp_id_c = PSQLutils.ps_get_count(ps_co);		//the one with the wrong base field;
				PSQLutils.ps_set_param(ps_ca, 1, snp_id);
				snp_id_c += PSQLutils.ps_get_count(ps_ca);			//the one with the wrong base field;
				
				PSQLutils.ps_set_param(ps_co, 1, new_snp_id);
				int new_snp_id_c = PSQLutils.ps_get_count(ps_co);	//the one with the right base field;
				PSQLutils.ps_set_param(ps_ca, 1, new_snp_id);
				new_snp_id_c += PSQLutils.ps_get_count(ps_ca);		//the one with the right base field;

				
				if (new_snp_id_c == 0) {  //number of entries (annotation and observation) pointing to the correct snp. 
					
					/*
					 * if nothing points to the correct entry, just delete it
					 * and update the base field in the incorrect entry, then
					 * delete the duplicate.
					 */

					//String Q6 = "update snp set canonical = '" + new_base + "' where snp_id = " + snp_id;
					PSQLutils.ps_set_param(ps_u3, 1, new_base);
					PSQLutils.ps_set_param(ps_u3, 2, snp_id);
					ch_gen_name += PSQLutils.ps_executeUpdate(ps_u3);
					//String Q5 = "delete from snp where snp_id = "+ snp_id;
					PSQLutils.ps_set_param(ps_d1, 1, new_snp_id);
					deleted += PSQLutils.ps_executeUpdate(ps_d1);
					
					
					LB.notice("Thread " + threadNo + " Resolved (" + snp_id + ") by deleting snp_id = " + new_snp_id);

				} else {
					
					/*
					 * there are some entries pointing to the real one. Figure
					 * out which has fewer entries, then delete that one.
					 */
					
					if (snp_id_c > new_snp_id_c){					
						
						/* first flip the two snp_ids */
						
						int t_snp_id = snp_id;
						snp_id = new_snp_id;
						new_snp_id = t_snp_id;
						
						/*
						 * we can reuse the code below to update observations
						 * and annotation using the flipped IDs.
						 */
						
					}
				
					//String Q3 = "update observations set snp_id = " + new_snp_id + " where snp_id = " + snp_id;
					PSQLutils.ps_set_param(ps_u1, 1, new_snp_id);
					PSQLutils.ps_set_param(ps_u1, 2, snp_id);
					PSQLutils.ps_executeUpdate(ps_u1);
	
					//String Q4 = "update annotation set snp_id = " + new_snp_id + " where snp_id = " + snp_id;
					PSQLutils.ps_set_param(ps_u2, 1, new_snp_id);
					PSQLutils.ps_set_param(ps_u2, 2, snp_id);
					PSQLutils.ps_executeUpdate(ps_u2);
					
					/* Everything has been moved, so now we can delete the old one. */
					
					//String Q5 = "delete from snp where snp_id = "+ snp_id;
					PSQLutils.ps_set_param(ps_d1, 1, snp_id);
					deleted += PSQLutils.ps_executeUpdate(ps_d1);

					 /* reusing the same count again, just to get the order of events correct.  
					  * DON't CHANGE either variable above! */
					
					if (snp_id_c > new_snp_id_c) { //update the snp record to reflect the correct base.  
						//String Q6 = "update snp set canonical = '" + new_base + "' where snp_id = " + snp_id;
						PSQLutils.ps_set_param(ps_u3, 1, new_base);
						PSQLutils.ps_set_param(ps_u3, 2, new_snp_id);
						ch_gen_name += PSQLutils.ps_executeUpdate(ps_u3);
						
						LB.notice("Thread " + threadNo + " Resolved (" + new_snp_id + 
								") by deleting snp_id = " + snp_id + " after a fliping and migrating");
					} else {
						LB.notice("Thread " + threadNo + " Resolved (" + snp_id + 
								") by deleting snp_id = " + new_snp_id + " after migrating");
					}
				}
			} else {
				//String Q6 = "update snp set canonical = '" + new_base + "' where snp_id = " + snp_id;
				PSQLutils.ps_set_param(ps_u3, 1, new_base);
				PSQLutils.ps_set_param(ps_u3, 2, snp_id);
				ch_gen_name += PSQLutils.ps_executeUpdate(ps_u3);
				LB.notice("Thread " + threadNo + " Resolved (" + snp_id + ") by updating it's base field");
			}
			PSQLutils.close_resultset(rs2);
		}		
		
		int bufferSize = buffer.size();
		if (bufferSize % 1000 == 0) {
			LB.debug("thread " + threadNo + " reports " + count + " snpids processed " +
					"and buffer (max 50k) holding " + buffer.size());
		}	
	}

	/**
	 * Remove and close all PrintStream in the list except for System.out which
	 * is only removed.
	 */
	private void shutdown() {
		clear_buffer();
		threads_running -= 1;
		if (threads_running ==0) {
			if (ps_i1 != null) {	PSQLutils.ps_close(ps_i1); }
			if (ps1   != null) {	PSQLutils.ps_close(ps1)  ; }
			if (ps_u1 != null) {	PSQLutils.ps_close(ps_u1); }
			if (ps_u2 != null) {	PSQLutils.ps_close(ps_u2); }
			if (ps_d1 != null) {	PSQLutils.ps_close(ps_d1); }
			if (ps_u3 != null) {	PSQLutils.ps_close(ps_u3); }
			LB.notice("snps looked at: " + count);
			LB.notice("snps changed  : " + ch_gen_name);
			LB.notice("snps deleted  : " + deleted);
		}
		db.close();
	}

	/**
	 * Close the Thread
	 */
	public void close() {
		terminate = true;
		synchronized (buffer) {
			buffer.notifyAll();
		}
	}


	/**
	 * Unsupported Object method clone
	 * 
	 * @return
	 * @throws CloneNotSupportedException
	 */
	public Object clone() throws CloneNotSupportedException {
		throw new CloneNotSupportedException();
		// Can't clone a Singleton
	}

}
