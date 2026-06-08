from functools import reduce

print(bin(reduce(lambda x, y: x | y, [int(b, 2) for b in ["111100", "010111", "101110"]]))[2:])







binary_numbers = ["111100", "010111", "101110"]


or_result = 0
for bin_num in binary_numbers:
    or_result |= int(bin_num, 2)


print(bin(or_result)[2:])







print(bin(sum(int(b, 2) for b in ["111100", "010111", "101110"]))[2:])
