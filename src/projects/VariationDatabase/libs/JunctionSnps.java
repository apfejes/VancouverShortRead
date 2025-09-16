package src.projects.VariationDatabase.libs;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;
import java.util.List;

import org.ensembl.datamodel.Exon;
import org.ensembl.datamodel.Location;

import src.lib.Ensembl;
import src.lib.IterableIterator;
import src.lib.ioInterfaces.FileOut;
import src.lib.ioInterfaces.HTMLOut;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.VariationDatabase.objects.EnsemblMaps;
import src.projects.VariationDatabase.objects.SNPRecord;



// ESCA-JAVA0014: ignore static only warning.
/**
 * A class written to assist in finding specific snps in junctions.
 * @author afejes
 * @version $Revision: 3520 $
 */
public class JunctionSnps {
	
	
	// ESCA-JAVA0138: ignore too many parameters
	/*public static ArrayList<String> getJunctionSnps (int[] library_id, SNPsInRegion sir,
			String chromosome, int min_obs_normal, int min_percent, boolean drop_negative_quality) {
		
		ArrayList<String> all = new ArrayList<String>();
		
		
		//store start and direction.
		HashMap<Integer, Integer> starts = new HashMap<Integer, Integer>();
		HashMap<Integer, Integer> ends = new HashMap<Integer, Integer>();
		HashMap<Integer, String> names_start = new HashMap<Integer, String>();
		HashMap<Integer, String> names_end= new HashMap<Integer, String>();
		
		
		Location loc = new Location("chromosome", chromosome);
		
		List<Exon> tempExon = Ensembl.get_exons(loc);
		Exon[] exon_list  = tempExon.toArray(new Exon[tempExon.size()]);
		
		 
		for (Exon ex : exon_list) {
			Location l = ex.getLocation();
			int direction = l.getStrand();
			String geneName = ex.getGene().getDisplayName();
			int start = l.getStart();
			int end = l.getEnd();
			if (!starts.containsKey(start)) {
				starts.put(start, direction);
				names_start.put(start, geneName);
			}
			if (!ends.containsKey(end)) {
				ends.put(end, direction);
				names_end.put(end, geneName);
			}	
		}
		
		Iterator<Integer> st = starts.keySet().iterator();
		for (int start : new IterableIterator<Integer>(st)) {			
			int direction = starts.get(start);
			ArrayList<String> junctionsnps = null;
			if (direction == 1) {
				junctionsnps = sir.get_snps_no_annotations(library_id, chromosome, start-2, 
						start+1, min_obs_normal, min_percent, drop_negative_quality);
			} else if (direction == 2) {
				junctionsnps = sir.get_snps_no_annotations(library_id, chromosome, start-2 , 
						start+2, min_obs_normal, min_percent, drop_negative_quality);
			} else {
				junctionsnps = sir.get_snps_no_annotations(library_id, chromosome, start-2, 
						start+2, min_obs_normal, min_percent, drop_negative_quality);
			}
			if (junctionsnps != null && !junctionsnps.isEmpty()) {
				String gene_name = names_start.get(start);			
				for (String js : junctionsnps) {
					boolean dbsnp = false;
					if (!js.startsWith("\t")) {
						String[] fields = js.split("\t");
						ArrayList<String> annot = sir.get_annotations(Integer.valueOf(fields[0]));
						// ESCA-JAVA0049:
						for (String a: annot) {		 
							if (a.contains("dbsnp")) {
								dbsnp = true;
							}
						}
						all.add(gene_name + "\tstart\t" + start + "\t" + js + ((dbsnp)? "\tdbsnp" : "\tndbs"));
					}
				}
			}
		}
		
		st = ends.keySet().iterator();
		for (int end : new IterableIterator<Integer>(st)) {	
			int direction = ends.get(end);
			ArrayList<String> junctionsnps = null;
			if (direction == 1) {
				junctionsnps = sir.get_snps_no_annotations(library_id, chromosome, end-2, 
						end+2, min_obs_normal, min_percent, drop_negative_quality);
			} else if (direction == 2) {
				junctionsnps = sir.get_snps_no_annotations(library_id, chromosome, end-1 , 
						end+2, min_obs_normal, min_percent, drop_negative_quality);
			} else {
				junctionsnps = sir.get_snps_no_annotations(library_id, chromosome, end-2, 
						end+2, min_obs_normal, min_percent, drop_negative_quality);
			}
			if (junctionsnps != null && !junctionsnps.isEmpty()) {
				String gene_name = names_end.get(end);
				for (String js : junctionsnps) { 
					boolean dbsnp = false;
					if (!js.startsWith("\t")) {
						String[] fields = js.split("\t");
						ArrayList<String> annot = sir.get_annotations(Integer.valueOf(fields[0]));
						
						// ESCA-JAVA0049:
						for (String a: annot) {		 
							if (a.contains("dbsnp")) {
								dbsnp = true;
							}
						}
						all.add(gene_name + "\tend\t" + end + "\t" + js + ((dbsnp)? "\tdbsnp" : "\tndbs"));
					}
				}
			}
		}
		
		
		return all;
	}
	
*/
	// ESCA-JAVA0138: ignore too many parameters
	public static void getJunctionSnps2 (Log_Buffer LB, int[] library_ids, SNPsInRegion sir,
			String chromosome, int min_obs, int min_cov, float min_percent,  EnsemblMaps map, FileOut full,
			FileOut summary, HTMLOut html, boolean drop_negative_quality, float max_normal_ratio, float percent_diff) {		

		//store start and ends.
		HashMap<Integer, Integer> starts = new HashMap<Integer, Integer>();
		HashMap<Integer, Integer> ends = new HashMap<Integer, Integer>();
		
		Location loc = new Location("chromosome", chromosome);
		
		List<Exon> tempExon = Ensembl.get_exons(loc);
		Exon[] exon_list  = tempExon.toArray(new Exon[tempExon.size()]);
		for (Exon ex : exon_list) {

			Location l = ex.getLocation();
			int direction = l.getStrand();
			int start = l.getStart();
			int end = l.getEnd();
			if (!starts.containsKey(start)) {
				starts.put(start, direction);
			}
			if (!ends.containsKey(end)) {
				ends.put(end, direction);
			}
		}
	
		
		
		ArrayList<SNPRecord> junctionsnps = new ArrayList<SNPRecord>();
		Iterator<Integer> st = starts.keySet().iterator();
		for (int start : new IterableIterator<Integer>(st)) {			
			int direction = starts.get(start);
			if (direction == 1) {
				junctionsnps.addAll(sir.get_snps_in_region(library_ids, chromosome, start-2, 
						start+1, drop_negative_quality));
			} else if (direction == 2) {
				junctionsnps.addAll(sir.get_snps_in_region(library_ids, chromosome, start-2 , 
						start+2, drop_negative_quality));
			} else {
				junctionsnps.addAll(sir.get_snps_in_region(library_ids, chromosome, start-2, 
						start+2, drop_negative_quality));
			}
		}
			
		LB.debug("Retrieving snps from exon ends...");
		st = ends.keySet().iterator();
		for (int end : new IterableIterator<Integer>(st)) {	
			int direction = ends.get(end);
			if (direction == 1) {
				junctionsnps.addAll(sir.get_snps_in_region(library_ids, chromosome, end-2, 
						end+2, drop_negative_quality));
			} else if (direction == 2) {
				junctionsnps.addAll(sir.get_snps_in_region(library_ids, chromosome, end-1 , 
						end+2, drop_negative_quality));
			} else {
				junctionsnps.addAll(sir.get_snps_in_region(library_ids, chromosome, end-2, 
						end+2, drop_negative_quality));
			}
		}
				
		sir.process_snp_resultset_summary(junctionsnps, library_ids, map,
				min_obs, min_cov, min_percent, max_normal_ratio, percent_diff,
				full, summary, html);
	}

	
	
	
}
