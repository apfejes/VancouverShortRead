package src.projects.MutationAnalysis;


import java.sql.ResultSet;
import java.util.HashSet;

import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.libs.PSQLutils;

/**
 * @version 1.0
 * @author alirezak
 *
 */

public class ExportSNPidsPerLibraryThreaded implements Runnable{
	
	private String libName;
	private String output;
	private Boolean available = true;
	private Boolean assigned = false;
	private Boolean done = false;
	
	private PSQLutils db = null;
	private static Log_Buffer LB = null;
	private final int threadNo;

	public ExportSNPidsPerLibraryThreaded(Log_Buffer logbuffer, String constFile, String database, int threadnum) {
		db = new PSQLutils(logbuffer, constFile, database);
		LB = logbuffer;
		threadNo = threadnum;		
	}

	// ESCA-JAVA0143:
	public synchronized boolean isAvailable(){
		return available;	
	}

	public synchronized boolean isAssigned(){
		return assigned;	
	}


	// ESCA-JAVA0143:
	public synchronized void assignLibraryImport(String lib, String out){
		libName = lib;
		output = out;
		available = false;
		assigned = true;
		//notifyAll();
	}
	
	// ESCA-JAVA0143:
	private synchronized boolean isDone(){
		return done;
	}
	
	
	// ESCA-JAVA0143:
	public synchronized void setDone(){
		done = true;
	}
	
	private synchronized void setAvailable(){
		available = true;
		assigned = false;						
	}
	
	private void importLibrary(){
		LB.debug("importing snps from " + libName + " by " + threadNo);
		int libraryId = -1;
		String q = "select library_id from library where name = '" + libName + "'";
		ResultSet rs = db.select_statement(q);
		if (PSQLutils.do_next(rs)) {
			libraryId = PSQLutils.get_field_Integer(rs, "library_id"); 
		} else {
			LB.error("no library with name " + libName + " was found in the database");
			setAvailable();
			return;
		}
		PSQLutils.close_resultset(rs);
		q = "select snp_id from observations where library_id = " + libraryId;
		//q += " limit 10";
		rs = db.select_statement(q);
		int c = 0;
		
		//to remove redundant snpids.
		HashSet <Integer> map = new HashSet <Integer> ();
 
		while (PSQLutils.do_next(rs)) {
			int snpId = PSQLutils.get_field_Integer(rs, "snp_id");
			if (!map.contains(snpId)) {
				map.add(snpId);
				c++;
			}
		}
		
		FileOut fo = new FileOut (LB, output, false);
		fo.writeln("#\tsnp_id");
		for (int snpId:map){
			fo.writeln(String.valueOf(snpId));
		}
		fo.close();
		PSQLutils.close_resultset(rs);
		LB.notice("Thread " + threadNo + " imported " + c + " snps from " + libName);
		setAvailable();
		
	}
	
	@Override
	public void run() {
		LB.debug("Thread " + threadNo + " started");
		while (!isDone()){			
			//LB.debug("trying to access " + threadNo);
			//synchronized (assigned) {

				if (isAssigned()){
					//LB.debug("access granted " + threadNo + " library is assigned");
					importLibrary();
				} else {
					//LB.debug("access granted " + threadNo + " library is not assigned");
					try {
						// ESCA-JAVA0087:to reduce the computation time
						Thread.sleep(100);
					} catch (InterruptedException e) {
						LB.error("something went wrong on wait " + threadNo);
						LB.die();
					}
					/*
					 * not sure what is wrong with this.
					try {
						wait();
					} catch (InterruptedException e) {
						LB.error("something went wrong on wait " + threadNo);
						LB.die();
					}
					*/
				}
			//}
		}
		LB.debug(" * Thread " + threadNo + " terminating");
		closeThread();
	}

	private void closeThread() {
		db.close();		
	}

}
