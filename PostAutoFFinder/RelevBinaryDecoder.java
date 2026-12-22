package PostAutoFFinder;

import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.Arrays;

public final class RelevBinaryDecoder {
    private static final int MATCH_RECORD_BYTES = 8;
    private static final int TARGETS_PER_GROUP = 16;

    private RelevBinaryDecoder() {
    }

    public static AutoOffTargetSearchAlign.PositionsRes decode(
            ByteBuffer source, int targetCount) {
        if (targetCount <= 0) {
            throw new IllegalArgumentException("targetCount must be positive");
        }

        ByteBuffer records = source.duplicate().order(ByteOrder.LITTLE_ENDIAN);
        int offset = records.position();
        int limit = records.limit();

        // Most records carry one or two targets, so size the output once from the
        // record count instead of growing it from a small array.
        int recordCount = (limit - offset) / MATCH_RECORD_BYTES;
        int capacity = (int) Math.min(
                Integer.MAX_VALUE - 8L,
                Math.max(1_024L, recordCount + (long) recordCount / 4));
        int[] positions = new int[capacity];
        int[] targetIds = new int[capacity];
        int count = 0;
        int[] lastPosition = new int[targetCount];
        Arrays.fill(lastPosition, -1);

        boolean foundTerminator = false;
        for (; offset + MATCH_RECORD_BYTES <= limit; offset += MATCH_RECORD_BYTES) {
            // One record: uint32 position, uint16 match mask, uint8 group, uint8 valid.
            long record = records.getLong(offset);
            int position = (int) record;
            int matchMask = (int) (record >>> 32) & 0xFFFF;
            int groupId = (int) (record >>> 48) & 0xFF;
            int valid = (int) (record >>> 56) & 0xFF;

            if (valid == 0) {
                foundTerminator = true;
                break;
            }
            if (valid != 1 || position < 0 || matchMask == 0) {
                throw new IllegalArgumentException("Invalid FPGA match record");
            }

            if (count > positions.length - TARGETS_PER_GROUP) {
                int grown = (int) Math.min(
                        Integer.MAX_VALUE - 8L, positions.length + (long) positions.length / 2 + TARGETS_PER_GROUP);
                positions = Arrays.copyOf(positions, grown);
                targetIds = Arrays.copyOf(targetIds, grown);
            }

            int groupOffset = groupId * TARGETS_PER_GROUP;
            // Visit only the set bits, lowest first.
            while (matchMask != 0) {
                int targetId = groupOffset + Integer.numberOfTrailingZeros(matchMask);
                matchMask &= matchMask - 1;

                if (targetId >= targetCount) {
                    throw new IllegalArgumentException(
                            "FPGA match references target " + targetId
                                    + " but only " + targetCount + " targets were provided");
                }
                int previous = lastPosition[targetId];
                if (position < previous) {
                    throw new IllegalStateException(
                            "FPGA positions decreased for target " + targetId + ": "
                                    + previous + " to " + position);
                }
                if (position == previous) {
                    continue;
                }

                positions[count] = position;
                targetIds[count] = targetId;
                count++;
                lastPosition[targetId] = position;
            }
        }

        if (!foundTerminator) {
            throw new IllegalArgumentException("FPGA output does not contain a termination record");
        }
        return new AutoOffTargetSearchAlign.PositionsRes(
                Arrays.copyOf(targetIds, count), Arrays.copyOf(positions, count));
    }
}
