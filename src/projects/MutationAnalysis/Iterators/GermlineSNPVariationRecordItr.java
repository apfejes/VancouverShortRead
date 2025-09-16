package src.projects.MutationAnalysis.Iterators;

import java.util.ArrayList;
import java.util.Iterator;

import src.lib.ioInterfaces.FileIn;
import src.lib.ioInterfaces.Log_Buffer;
import src.projects.Utilities.Utils;
import src.projects.VariationDatabase.objects.SNP_TYPE;
import src.projects.VariationDatabase.objects.VariationRecord;

public class GermlineSNPVariationRecordItr implements VariationItrInterface, Iterator<VariationRecord> {

	private static Log_Buffer LB;
	private ArrayList <VariationRecord> buffer;
	private FileIn fileHandler;
	private long lineNumber;
	private String header;
	private String inputFile;
	public GermlineSNPVariationRecordItr(Log_Buffer LB, String file){
		GermlineSNPVariationRecordItr.LB = LB;
		buffer = new ArrayList <VariationRecord> ();
		fileHandler = new FileIn (LB, file, "\t", true);
		lineNumber = 0;
		header = null;
		inputFile = file;
		
	}

	@Override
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

	@Override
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
			 * germline format (used in NBL analysis)
			 * #id     chr     position        alt     canonical       frequency_in_target_samples     frequency_in_1000genome_samples p_value mutated_1000genome      mutated_libs    mutated_libs_num        snp_type
			 * -1      Y       8687693 A       T       0.05    0.0     0.0     0       HS1796  1       unknown
			 */
			
			if (line.length != 12){
				LB.error("error in germline format: expecting 12 fields seeing " + line.length + " in line " + lineNumber );
				LB.die();
			}
			return new VariationRecord('S', line[1], Integer.valueOf(line[0]), Integer.valueOf(line[2]), 
					Integer.valueOf(line[2]), line[3], line[4], line[9], 
					SNP_TYPE.UNKNOWN, -1, -1, line[5]+"\t"+line[6]+"\t"+line[7]+"\t"+line[8]);
		}
		fileHandler.close();
		return null;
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
		return new GermlineSNPVariationRecordItr(LB, inputFile);
	}

	@Override
	public void remove() {
		// TODO Auto-generated method stub
		
	}

}
