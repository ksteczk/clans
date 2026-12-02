package clans.model;

import java.util.*;

import clans.model.proteins.AminoAcidSequence;
import clans.model.proteins.MinimalAttractionValue;
import clans.model.proteins.MinimalHsp;

public class SelectedSubsetHandling {

	public static MinimalHsp[] get_blasthits(MinimalHsp[] blasthits,
			int[] selectednames) {
		if (blasthits == null || selectednames == null || selectednames.length == 0) {
			return new MinimalHsp[0];
		}
		// Convert old sequence indices to new [0..selectednames.length-1] and drop edges outside the subset
		ArrayList<MinimalHsp> tmpvec = new ArrayList<MinimalHsp>();
		HashMap<Integer, Integer> oldToNew = new HashMap<Integer, Integer>(
				(int) (selectednames.length / 0.75f) + 1, 0.75f);

		for (int i = 0; i < selectednames.length; i++) {
			oldToNew.put(selectednames[i], i);
		}

		for (int i = 0; i < blasthits.length; i++) {
			Integer newQ = oldToNew.get(blasthits[i].query);
			Integer newH = oldToNew.get(blasthits[i].hit);
			if (newQ != null && newH != null) {
				tmpvec.add(new MinimalHsp(newQ.intValue(), newH.intValue(), blasthits[i].val));
			}
		}

		return tmpvec.toArray(new MinimalHsp[0]);
	}

	public static MinimalAttractionValue[] get_myattvals(MinimalAttractionValue[] myattvals,
			int[] selectednames) {
		if (myattvals == null || selectednames == null || selectednames.length == 0) {
			return new MinimalAttractionValue[0];
		}
		// Convert old sequence indices to new [0..selectednames.length-1] and drop edges outside the subset
		ArrayList<MinimalAttractionValue> tmpvec = new ArrayList<MinimalAttractionValue>();
		HashMap<Integer, Integer> oldToNew = new HashMap<Integer, Integer>(
				(int) (selectednames.length / 0.75f) + 1, 0.75f);
		for (int i = 0; i < selectednames.length; i++) {
			oldToNew.put(selectednames[i], i);
		}

		for (int i = 0; i < myattvals.length; i++) {
			Integer newQ = oldToNew.get(myattvals[i].query);
			Integer newH = oldToNew.get(myattvals[i].hit);
			if (newQ != null && newH != null) {
				tmpvec.add(new MinimalAttractionValue(newQ.intValue(), newH.intValue(), myattvals[i].att));
			}
		}
		return tmpvec.toArray(new MinimalAttractionValue[0]);
	}

	public static float[][] get_mymovearr(float[][] mymovearr, int[] selectednames) {
		int elements = selectednames.length;
		float[][] retarr = new float[elements][3];
		for (int i = 0; i < elements; i++) {
			retarr[i] = mymovearr[selectednames[i]];
		}
		return retarr;
	}

	public static float[][] get_myposarr(float[][] myposarr, int[] selectednames) {
		int elements = selectednames.length;
		float[][] retarr = new float[elements][3];
		for (int i = 0; i < elements; i++) {
			retarr[i] = myposarr[selectednames[i]];
		}
		return retarr;
	}

	public static AminoAcidSequence[] get_sequences(AminoAcidSequence[] inaln,
			int[] selectednames) {
		int elements = selectednames.length;
		AminoAcidSequence[] retarr = new AminoAcidSequence[elements];
		for (int i = 0; i < elements; i++) {
			retarr[i] = inaln[selectednames[i]];
		}
		return retarr;
	}

	public static String[] get_namearr(String[] namearr, int[] selectednames) {
		int elements = selectednames.length;
		String[] retarr = new String[elements];
		for (int i = 0; i < elements; i++) {
			retarr[i] = namearr[selectednames[i]];
		}
		return retarr;
	}

	public static float[] get_weights(float[] weights, int[] selectednames) {
		if (weights == null) {
			return null;
		}
		int elements = selectednames.length;
		float[] retarr = new float[elements];
		for (int i = 0; i < elements; i++) {
			retarr[i] = weights[selectednames[i]];
		}// end for i
		return retarr;
	}
}
