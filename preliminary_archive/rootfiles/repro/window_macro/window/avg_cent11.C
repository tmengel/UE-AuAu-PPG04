#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent11()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-16.3531,227.8704,92.66758);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et_cent11_fx1052[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent11_fy1052[8] = { 0.4089531, 1.616421, 4.817691, 11.97679, 22.26904, 35.70098, 52.35905, 67.08965 };
   Double_t g_avg_et_cent11_fex1052[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent11_fey1052[8] = { 0.000350725, 0.001397423, 0.004201091, 0.01054088, 0.01981121, 0.03214268, 0.04751636, 0.06142419 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent11_fx1052,g_avg_et_cent11_fy1052,g_avg_et_cent11_fex1052,g_avg_et_cent11_fey1052);
   gre->SetName("g_avg_et_cent11");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent111052 = new TH1F("Graph_g_avg_et_cent111052","Graph",100,0,185.8);
   Graph_g_avg_et_cent111052->SetMinimum(0);
   Graph_g_avg_et_cent111052->SetMaximum(87.21655);
   Graph_g_avg_et_cent111052->SetDirectory(nullptr);
   Graph_g_avg_et_cent111052->SetStats(0);
   Graph_g_avg_et_cent111052->SetLineWidth(2);
   Graph_g_avg_et_cent111052->SetMarkerStyle(20);
   Graph_g_avg_et_cent111052->SetMarkerSize(1.2);
   Graph_g_avg_et_cent111052->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent111052->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent111052->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent111052->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent111052->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent111052->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent111052->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent111052->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent111052->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent111052->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent111052->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent111052->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent111052->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent111052->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent111052->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent111052->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent111052->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent111052->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent111052->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent111052->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent111052);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"22-24%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
