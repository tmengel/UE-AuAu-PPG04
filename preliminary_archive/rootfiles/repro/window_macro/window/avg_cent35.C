#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent35()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-1.189395,227.8704,6.739902);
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
   
   Double_t g_avg_et_cent35_fx1076[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent35_fy1076[8] = { 0.0300442, 0.1185418, 0.3527293, 0.8739976, 1.620428, 2.593314, 3.806375, 4.879567 };
   Double_t g_avg_et_cent35_fex1076[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent35_fey1076[8] = { 8.296788e-05, 0.0003311048, 0.0009983325, 0.002509994, 0.004722195, 0.007682084, 0.01135131, 0.01469554 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent35_fx1076,g_avg_et_cent35_fy1076,g_avg_et_cent35_fex1076,g_avg_et_cent35_fey1076);
   gre->SetName("g_avg_et_cent35");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent351076 = new TH1F("Graph_g_avg_et_cent351076","Graph",100,0,185.8);
   Graph_g_avg_et_cent351076->SetMinimum(0);
   Graph_g_avg_et_cent351076->SetMaximum(6.343437);
   Graph_g_avg_et_cent351076->SetDirectory(nullptr);
   Graph_g_avg_et_cent351076->SetStats(0);
   Graph_g_avg_et_cent351076->SetLineWidth(2);
   Graph_g_avg_et_cent351076->SetMarkerStyle(20);
   Graph_g_avg_et_cent351076->SetMarkerSize(1.2);
   Graph_g_avg_et_cent351076->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent351076->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent351076->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent351076->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent351076->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent351076->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent351076->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent351076->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent351076->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent351076->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent351076->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent351076->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent351076->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent351076->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent351076->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent351076->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent351076->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent351076->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent351076->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent351076->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent351076);
   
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
      tex = new TLatex(0.19,0.75,"70-72%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
