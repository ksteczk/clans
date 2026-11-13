package clans.model.proteins;

public class MinimalHsp implements Comparable<MinimalHsp> {

	private static final double[] EMPTY_VALS = new double[0];

	public final int query;
	public final int hit;
	public double[] val = EMPTY_VALS;

	/**
	 * 
	 */
	public MinimalHsp() {
		this.query = -1;
		this.hit = -1;
	}

	/**
	 * 
	 * @param i1
	 * @param i2
	 */
	public MinimalHsp(int i1, int i2) {
		this.query = i1;
		this.hit = i2;
	}

	/**
	 * 
	 * @param i1
	 * @param i2
	 * @param pv
	 */
	public MinimalHsp(int i1, int i2, double[] pv) {
		this.query = i1;
		this.hit = i2;
		this.val = pv;
	}

	/**
	 * 
	 * @param i1
	 * @param i2
	 * @param pv
	 */
	public MinimalHsp(int i1, int i2, double pv) {
		this.query = i1;
		this.hit = i2;
		this.val = new double[1];
		val[0] = pv;
	}

	/**
	 * 
	 * @param pv
	 */
	public void addpval(double pv) {
		int length = val.length;
		double[] tmp = new double[length + 1];
		for (int i = 0; i < length; i++) {
			tmp[i] = val[i];
		}// end for i
		tmp[length] = pv;
		val = tmp;
	}

	/**
	 * Only depends on query and hit. Uses golden-ratio mixing to avoid
	 * diagonal collisions on (query, hit) index grids.
	 */
	@Override
	public int hashCode() {
		int h = query * 0x9E3779B9 ^ hit;
		return h ^ (h >>> 16);
	}

	@Override
	public int compareTo(MinimalHsp other) {
		int cmp = Integer.compare(this.query, other.query);
		return (cmp != 0) ? cmp : Integer.compare(this.hit, other.hit);
	}

	/**
	 * True if both objects have the same value for query and hit.
	 * The val field is ignored.
	 * This way a MinimalHsp object can be used as key and value
	 * in hash table. This saves memory.
	 * @param obj
	 */
	@Override
	public boolean equals(Object obj) {
		if (this == obj)
			return true;
		if (obj == null)
			return false;
		if (getClass() != obj.getClass())
			return false;

		MinimalHsp other = (MinimalHsp) obj;

		return (query == other.query && hit == other.hit);
	}
}
