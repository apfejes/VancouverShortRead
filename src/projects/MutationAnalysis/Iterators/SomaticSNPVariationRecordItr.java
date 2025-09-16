package src.projects.MutationAnalysis.Iterators;

import java.util.ArrayList;
import java.util.Iterator;

import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.SNP_TYPE;
import src.projects.VariationDatabase.objects.VariationRecord;

public class SomaticSNPVariationRecordItr implements VariationItrInterface, Iterator<VariationRecord>  {

	private static Log_Buffer LB;
	private ArrayList <VariationRecord> buffer;
	private FileIn fileHandler;
	private long lineNumber;
	private String header;
	private String inputFile;
	public SomaticSNPVariationRecordItr(Log_Buffer LB, String file){
		SomaticSNPVariationRecordItr.LB = LB;
		buffer = new ArrayList <VariationRecord> ();
		fileHandler = new FileIn (LB, file, "\t", true);
		lineNumber = 0;
		inputFile = file;
	}

	public boolean hasNext() {
		if (buffer.size() > 0){
			return true;
		}
		
		VariationRecord vr = next();
		if (vr == null){
			return false;
		}
		
		buffer.add(vr);
		return true;
	}

	public VariationRecord next() {
		if (buffer.size() > 0){
			VariationRecord vr = buffer.get(0);
			buffer.remove(0);
			return vr;
		}
		
		//read the next variation;
		String line [];
		while ((line = fileHandler.get_next())!=null){
			lineNumber ++;
			if (line[0].startsWith("#")){
				header = Utils.stringArrayToString(line, "\t");
				continue;
			}
			/**
			 * somatic format (used in the first group of analysis).
			#id     chr     position        alternative     cannonical      coverage_snp    coverage_ref    cancer_count    normal_count    libIds  libCount        synFlag
			86544218        19      23414754        A       T       0       0       1       0       HS2972  1       nc

			 */	
			
			if (line.length != 12){
				LB.error("error in somatic format: expecting 12 fields seeing " + line.length + " in line " + lineNumber );
				LB.die();
			}
			
			SNP_TYPE st = SNP_TYPE.UNKNOWN;
			if (line[11].toLowerCase().equals("nc")){
				st = SNP_TYPE.NON_CODING;
			} else if (line[11].toLowerCase().equals("syn")){
				st = SNP_TYPE.SYNOUNYMOUS;
			} if (line[11].toLowerCase().equals("nsyn")){
				st = SNP_TYPE.NON_SYNOUNYMOUS;
			}
			
			return new VariationRecord('S', line[1], Integer.valueOf(line[0]), Integer.valueOf(line[2]), 
					Integer.valueOf(line[2]), line[3], line[4], line[9], st, Integer.valueOf(line[7]), Integer.valueOf(line[8]), "");
		}
		fileHandler.close();
		return null;
	}

	public void remove() {
		// TODO Auto-generated method stub
	}

	public void close(){
		fileHandler.close();
	}

	@Override
	public String getHeader() {
		return header;
	}

	@Override
	public Iterator<VariationRecord> iterator() {
		// TODO Auto-generated method stub
		return new SomaticSNPVariationRecordItr(LB, inputFile);
	}


}
