# Independent .NET BigInteger engine. All intervals are exact singletons.
$ErrorActionPreference = 'Stop'
function Get-PowerOfTwo([int]$Exponent) {
    return [System.Numerics.BigInteger]::Pow(2,$Exponent)
}
function Assert-UpperBound([bigint]$Value,[bigint]$Upper,[string]$Label) {
    if ($Value -gt $Upper) { throw $Label }
}
function Get-IntegerPower([bigint]$Value,[int]$Exponent) {
    return [System.Numerics.BigInteger]::Pow($Value,$Exponent)
}
# Sum the constants in the dyadic q majorant, crossing construction and field conversion.
Assert-UpperBound (38*4) (Get-PowerOfTwo 23) 'determinant'
$costCross=4*(Get-IntegerPower 144 3)
Assert-UpperBound $costCross (Get-PowerOfTwo 24) 'crossings'
$wired=2*(Get-IntegerPower $costCross 2)
Assert-UpperBound $wired (Get-PowerOfTwo 49) 'wired'
Assert-UpperBound ((Get-IntegerPower 128 4)*128) (Get-IntegerPower 511 4) 'shells'
Assert-UpperBound (2*$wired+512) (Get-PowerOfTwo 51) 'square'
Assert-UpperBound (9+4+2+12+1) 32 'support'
Assert-UpperBound (64*3*18) 4096 'pressure tiling'
Write-Output 'C: square and pressure constants PASS'
# Reconstruct the cubic result starting with the geometric estimates.
Assert-UpperBound (6*49*6*49*512) (Get-PowerOfTwo 32) 'folds'
$norm=(Get-PowerOfTwo 28)*26*65
Assert-UpperBound ($norm*6) (Get-PowerOfTwo 43) 'sum of squares'
$volume=65*65*65
Assert-UpperBound ($volume*$volume*([bigint]6)) (Get-PowerOfTwo 512) 'failure'
Assert-UpperBound (256*(16*4+6*64)) (Get-PowerOfTwo 17) 'adjacent'
$bridge=(Get-IntegerPower ((Get-PowerOfTwo 32)*(Get-PowerOfTwo 43)*$volume*6) 2)*128+3*$volume
Assert-UpperBound $bridge (Get-PowerOfTwo 204) 'bridge'
Assert-UpperBound ((Get-PowerOfTwo 28)*26*2*8192) (Get-PowerOfTwo 60) 'same cluster'
# gamma >= 2^-6 m^4. Square gamma^2/2 <= 2^204 s^16 2^17 sqrt(gamma h m log).
$gammaPower=2*2-1
$mPower=4*$gammaPower+6*16*2-1
$cost=(Get-IntegerPower 64 $gammaPower)*(Get-IntegerPower ((Get-PowerOfTwo 204)*2*(Get-PowerOfTwo 17)) 2)*(Get-IntegerPower (Get-PowerOfTwo 61) 32)
if ($cost -ne (Get-PowerOfTwo 2414) -or $mPower -ne 203) {throw 'final exponents'}
Assert-UpperBound $cost (Get-IntegerPower 4088 $mPower) 'interpolation margin'
Assert-UpperBound (Get-IntegerPower 3 203) (Get-PowerOfTwo 405) 'tail series'
Write-Output "C: cubic constant 2^2414, power $mPower and interpolation margin PASS"
