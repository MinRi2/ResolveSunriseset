#include <iostream>
#include <math.h>
#include <time.h>
#include <string>

#define PI 3.141592653589793

using namespace std;

struct SolarCalData{
    int year;
    int month;
    int day;
    double timeZone;
    double lon; // degress E+
    double lat; // degress N+
};

double degToRad(double deg){
    return deg / 180 * PI;
}

double radToDeg(double rad){
    return rad / PI * 180;
}

// codes all from NOAA#main.js
double getJD(int year, int month, int mday){
    if (month <= 2) {
        year -= 1;
        month += 12;
    }

    int A = floor(year / 100.0);
    int B = 2 - A + floor(A / 4.0);
    double JD =floor(365.25 * (year + 4716)) + floor(30.6001 * (month + 1)) + mday + B - 1524.5;
    return JD;
}

double calcTimeJulianCent(double jd){
    return (jd - 2451545.0) / 36525.0;
}

double calcMeanObliquityOfEcliptic(double t) {
    double seconds = 21.448 - t * (46.815 + t * (0.00059 - t * 0.001813));
    double e0 = 23.0 + (26.0 + seconds / 60.0) / 60.0;
    return e0; // in degrees
}

double calcObliquityCorrection(double t) {
    double e0 = calcMeanObliquityOfEcliptic(t);
    double omega = 125.04 - 1934.136 * t;
    double e = e0 + 0.00256 * cos(degToRad(omega));
    return e; // in degrees
}

double calcGeomMeanLongSun(double t) {
    double L0 = 280.46646 + t * (36000.76983 + t * 0.0003032);
    while (L0 > 360.0) {
        L0 -= 360.0;
    }
    while (L0 < 0.0) {
        L0 += 360.0;
    }
    return L0; // in degrees
}

double calcEccentricityEarthOrbit(double t) {
    double e = 0.016708634 - t * (0.000042037 + 0.0000001267 * t);
    return e; // unitless
}

double calcGeomMeanAnomalySun(double t) {
    double M = 357.52911 + t * (35999.05029 - 0.0001537 * t);
    return M; // in degrees
}

double calcEquationOfTime(double t) {
    double epsilon = calcObliquityCorrection(t);
    double l0 = calcGeomMeanLongSun(t);
    double e = calcEccentricityEarthOrbit(t);
    double m = calcGeomMeanAnomalySun(t);

    double y = tan(degToRad(epsilon) / 2.0);
    y *= y;

    double sin2l0 = sin(2.0 * degToRad(l0));
    double sinm = sin(degToRad(m));
    double cos2l0 = cos(2.0 * degToRad(l0));
    double sin4l0 = sin(4.0 * degToRad(l0));
    double sin2m = sin(2.0 * degToRad (m));

    double Etime =
        y * sin2l0 -
        2.0 * e * sinm +
        4.0 * e * y * sinm * cos2l0 -
        0.5 * y * y * sin4l0 -
        1.25 * e * e * sin2m;
    return radToDeg(Etime) * 4.0; // in minutes of time
}

double calcSunEqOfCenter(double t) {
    double m = calcGeomMeanAnomalySun(t);
    double mrad = degToRad(m);
    double sinm = sin(mrad);
    double sin2m = sin(mrad + mrad);
    double sin3m = sin(mrad + mrad + mrad);
    double C =
        sinm * (1.914602 - t * (0.004817 + 0.000014 * t)) +
        sin2m * (0.019993 - 0.000101 * t) +
        sin3m * 0.000289;
    return C; // in degrees
}

double calcSunTrueLong(double t) {
    double l0 = calcGeomMeanLongSun(t);
    double c = calcSunEqOfCenter(t);
    double O = l0 + c;
    return O; // in degrees
}

double calcSunApparentLong(double t) {
    double o = calcSunTrueLong(t);
    double omega = 125.04 - 1934.136 * t;
    double lambda = o - 0.00569 - 0.00478 * sin(degToRad(omega));
    return lambda; // in degrees
}

double calcSunDeclination(double t) {
    double e = calcObliquityCorrection(t);
    double lambda = calcSunApparentLong(t);
    double sint = sin(degToRad(e)) * sin(degToRad(lambda));
    double theta = radToDeg(asin(sint));
    return theta; // in degrees
}

double calcHourAngleSunrise(double lat, double solarDec) {
    double latRad = degToRad(lat);
    double sdRad = degToRad(solarDec);
    double HAarg =
        cos(degToRad(90.833)) / (cos(latRad) * cos(sdRad)) -
        tan(latRad) * tan(sdRad);
    double HA = acos(HAarg);
    return HA; // in radians (for sunset, use -HA)
}

tm parseTime(double minutes){
    double floatHour = minutes / 60.0;
    double hour = floor(floatHour);
    double floatMinute = 60.0 * (floatHour - floor(floatHour));
    double minute = floor(floatMinute);
    double floatSec = 60.0 * (floatMinute - floor(floatMinute));
    double second = floor(floatSec + 0.5);

    if (second > 59) {
        second = 0;
        minute += 1;
    }

    if (minute > 59) {
        minute = 0;
        hour += 1;
    }

    tm result = {};
    result.tm_hour = int(hour);
    result.tm_min = int(minute);
    result.tm_sec = int(second);
    return result;
}

double calcNoonTime(const SolarCalData &data){
    int year = data.year, month = data.month, day = data.day;
    double lon = data.lon;
    double timeZone = data.timeZone;

    double jd = getJD(year, month, day);
    double tnoon = calcTimeJulianCent(jd - lon / 360.0);
    double eqtime = calcEquationOfTime(tnoon);

    double solNoonOffset = 720.0 - (lon * 4) - eqtime;
	double newt = calcTimeJulianCent(jd - 0.5 + solNoonOffset / 1440.0);
	eqtime = calcEquationOfTime(newt);
	double solNoonLocal = 720 - (lon * 4) - eqtime + (timeZone * 60.0); // in minutes
	while (solNoonLocal < 0.0) {
		solNoonLocal += 1440.0;
	}
	while (solNoonLocal >= 1440.0) {
		solNoonLocal -= 1440.0;
	}

	return solNoonLocal;
}

double calcSunriseSetUTC(double jd, double lon, double lat, bool rise) {
    double t = calcTimeJulianCent(jd);
    double eqTime = calcEquationOfTime(t);
    double solarDec = calcSunDeclination(t);
    double hourAngle = calcHourAngleSunrise(lat, solarDec);
    if (!rise) hourAngle = -hourAngle;
    double delta = lon + radToDeg(hourAngle);
    double timeUTC = 720 - (4.0 * delta) - eqTime;	// in minutes

    return timeUTC;
}

double calcSunriseSet(const SolarCalData &data, bool rise) {
    int year = data.year, month = data.month, day = data.day;
    double lon = data.lon, lat = data.lat;
    double timeZone = data.timeZone;

    double jd = getJD(year, month, day);

    double timeUTC = calcSunriseSetUTC(jd, lon, lat, rise);
    double newTimeUTC = calcSunriseSetUTC(jd + timeUTC / 1440.0, lon, lat, rise);
    return newTimeUTC + timeZone * 60.0;
}

// minRi2 resolved on 2025-10-19
int main()
{
    SolarCalData data = {};

    cin >> data.year >> data.month >> data.day;
    cin >> data.lon >> data.lat;
    cin >> data.timeZone;

    tm noonTime = parseTime(calcNoonTime(data));
    tm riseTime = parseTime(calcSunriseSet(data, true));
    tm setTime = parseTime(calcSunriseSet(data, false));

    char buffer[80];
    strftime(buffer, 80, "%H:%M:%S", &noonTime);
    printf("Solar Noon=%s\n", buffer);
    strftime(buffer, 80, "%H:%M:%S", &riseTime);
    printf("   Sunrise=%s\n", buffer);
    strftime(buffer, 80, "%H:%M:%S", &setTime);
    printf("    Sunset=%s\n", buffer);
    return 0;
}
